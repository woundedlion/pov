/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Lighting, Blinn-Phong, and face palette shading contracts.
 */
#pragma once

#include <array>
#include <cstddef>
#include <cmath>

#include "core/render/shading.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace shading_tests {

// --- Fragment::lerp ---------------------------------------------------------

/**
 * @brief Verifies Fragment::lerp reproduces each endpoint at t=0 and t=1.
 */
inline void test_fragment_lerp_endpoints() {
  Fragment a;
  a.pos = math::Vector(1, -2, 3);
  a.v0 = 1.0f;
  a.v1 = 2.0f;
  a.v2 = 3.0f;
  a.v3 = 4.0f;
  a.size = 5.0f;
  a.age = 6.0f;
  a.color = Color4(Pixel(1000, 2000, 3000), 0.2f);

  Fragment b;
  b.pos = math::Vector(-4, 1, -5);
  b.v0 = 10.0f;
  b.v1 = 20.0f;
  b.v2 = 30.0f;
  b.v3 = 40.0f;
  b.size = 50.0f;
  b.age = 60.0f;
  b.color = Color4(Pixel(4000, 8000, 12000), 0.8f);

  for (float t : {0.0f, 1.0f}) {
    const Fragment actual = Fragment::lerp(a, b, t);
    const Fragment &expected = t == 0.0f ? a : b;
    HS_EXPECT_NEAR(actual.pos.x, expected.pos.x, 1e-6f);
    HS_EXPECT_NEAR(actual.pos.y, expected.pos.y, 1e-6f);
    HS_EXPECT_NEAR(actual.pos.z, expected.pos.z, 1e-6f);
    HS_EXPECT_NEAR(actual.v0, expected.v0, 1e-6f);
    HS_EXPECT_NEAR(actual.v1, expected.v1, 1e-6f);
    HS_EXPECT_NEAR(actual.v2, expected.v2, 1e-6f);
    HS_EXPECT_NEAR(actual.v3, expected.v3, 1e-6f);
    HS_EXPECT_NEAR(actual.size, expected.size, 1e-6f);
    HS_EXPECT_NEAR(actual.age, expected.age, 1e-6f);
    HS_EXPECT_NEAR(actual.color.alpha, expected.color.alpha, 1e-6f);
    HS_EXPECT_EQ(actual.color.color.r, expected.color.color.r);
    HS_EXPECT_EQ(actual.color.color.g, expected.color.color.g);
    HS_EXPECT_EQ(actual.color.color.b, expected.color.color.b);
  }
}

/**
 * @brief Verifies the midpoint interpolates every register:
 *        pos/v0-v3/age/size/color.
 */
inline void test_fragment_lerp_midpoint_carries_registers() {
  Fragment a;
  a.pos = math::Vector(2, 0, -6);
  a.v0 = 0.0f;
  a.v1 = 0.0f;
  a.v2 = 0.0f;
  a.v3 = 0.0f;
  a.size = 4.0f;
  a.age = 0.0f;
  a.color = Color4(Pixel(2000, 4000, 6000), 0.0f);

  Fragment b;
  b.pos = math::Vector(0, 4, 10);
  b.v0 = 8.0f;
  b.v1 = 12.0f;
  b.v2 = 16.0f;
  b.v3 = 20.0f;
  b.size = 8.0f;
  b.age = 10.0f;
  b.color = Color4(Pixel(6000, 12000, 18000), 1.0f);

  Fragment m = Fragment::lerp(a, b, 0.5f);
  HS_EXPECT_NEAR(m.pos.x, 1.0f, 1e-6f);
  HS_EXPECT_NEAR(m.pos.y, 2.0f, 1e-6f);
  HS_EXPECT_NEAR(m.pos.z, 2.0f, 1e-6f);
  HS_EXPECT_NEAR(m.v0, 4.0f, 1e-6f);
  HS_EXPECT_NEAR(m.v1, 6.0f, 1e-6f);
  HS_EXPECT_NEAR(m.v2, 8.0f, 1e-6f);
  HS_EXPECT_NEAR(m.v3, 10.0f, 1e-6f);
  HS_EXPECT_NEAR(m.size, 6.0f, 1e-6f);
  HS_EXPECT_NEAR(m.age, 5.0f, 1e-6f);
  HS_EXPECT_NEAR(m.color.alpha, 0.5f, 1e-6f);
  HS_EXPECT_EQ(m.color.color.r, 4000);
  HS_EXPECT_EQ(m.color.color.g, 8000);
  HS_EXPECT_EQ(m.color.color.b, 12000);
}

/**
 * @brief Verifies lerp_registers interpolates v0-v3/age/size only and leaves
 *        pos and color at their struct defaults.
 */
inline void test_fragment_lerp_registers_leaves_pos_and_color_default() {
  Fragment a;
  a.pos = math::Vector(2, 0, 0);
  a.v0 = 0.0f;
  a.v1 = 0.0f;
  a.v2 = 0.0f;
  a.v3 = 0.0f;
  a.size = 4.0f;
  a.age = 0.0f;
  a.color = Color4(Pixel(2000, 4000, 6000), 1.0f);

  Fragment b;
  b.pos = math::Vector(0, 4, 0);
  b.v0 = 8.0f;
  b.v1 = 12.0f;
  b.v2 = 16.0f;
  b.v3 = 20.0f;
  b.size = 8.0f;
  b.age = 10.0f;
  b.color = Color4(Pixel(6000, 12000, 18000), 1.0f);

  const Fragment defaults;
  Fragment m = Fragment::lerp_registers(a, b, 0.5f);
  HS_EXPECT_NEAR(m.v0, 4.0f, 1e-6f);
  HS_EXPECT_NEAR(m.v1, 6.0f, 1e-6f);
  HS_EXPECT_NEAR(m.v2, 8.0f, 1e-6f);
  HS_EXPECT_NEAR(m.v3, 10.0f, 1e-6f);
  HS_EXPECT_NEAR(m.size, 6.0f, 1e-6f);
  HS_EXPECT_NEAR(m.age, 5.0f, 1e-6f);
  HS_EXPECT_NEAR(m.pos.x, defaults.pos.x, 1e-6f);
  HS_EXPECT_NEAR(m.pos.y, defaults.pos.y, 1e-6f);
  HS_EXPECT_NEAR(m.pos.z, defaults.pos.z, 1e-6f);
  HS_EXPECT_EQ(m.color.color.r, defaults.color.color.r);
  HS_EXPECT_EQ(m.color.color.g, defaults.color.color.g);
  HS_EXPECT_EQ(m.color.color.b, defaults.color.color.b);
  HS_EXPECT_NEAR(m.color.alpha, defaults.color.alpha, 1e-6f);
}

// --- fragment_edge_dist -----------------------------------------------------

/**
 * @brief Verifies fragment_edge_dist returns -v1/size (inward depth) for a
 *        well-sized face.
 */
inline void test_fragment_edge_dist_normal() {
  Fragment f;
  f.v1 = -0.5f; // negative = inside the face
  f.size = 2.0f;
  HS_EXPECT_NEAR(fragment_edge_dist(f), 0.25f, 1e-6f);
}

/**
 * @brief Verifies a degenerate (near-zero-size) face yields 0 rather than
 *        dividing by ~0.
 */
inline void test_fragment_edge_dist_degenerate_face() {
  Fragment f;
  f.v1 = -1.0f;
  f.size = 0.0f;
  HS_EXPECT_NEAR(fragment_edge_dist(f), 0.0f, 1e-6f);
  f.size = 0.5f * math::TOLERANCE;
  HS_EXPECT_NEAR(fragment_edge_dist(f), 0.0f, 1e-6f);
  f.size = math::TOLERANCE;
  HS_EXPECT_NEAR(fragment_edge_dist(f), 0.0f, 1e-6f);
  f.v1 = -math::TOLERANCE;
  f.size = 2.0f * math::TOLERANCE;
  HS_EXPECT_NEAR(fragment_edge_dist(f), 0.5f, 1e-6f);
}

// --- mesh_topology_slot -----------------------------------------------------

/**
 * @brief Verifies an in-range face index resolves to its topology class wrapped
 *        modulo the palette count.
 */
inline void test_mesh_topology_slot_in_range_wraps() {
  const uint16_t TOPOLOGY[] = {0, 5, 2};
  Fragment f;
  f.v2 = 1.0f; // face index 1 -> class 5
  HS_EXPECT_EQ((mesh_topology_slot<4>(f, TOPOLOGY, 3)), 1); // wrap(5, 4) == 1
}

// --- shade_blinn_phong ------------------------------------------------------

/**
 * @brief The half vector is unit length and bisects the view direction and the
 *        light tilted along the tangent.
 */
inline void test_blinn_phong_half() {
  const math::Vector UP(0, 0, 1);
  const math::Vector ZERO(0, 0, 0);

  // No tilt leaves the half vector on the view axis.
  math::Vector h = blinn_phong_half(UP, ZERO);
  HS_EXPECT_NEAR(h.x, 0.0f, 1e-6f);
  HS_EXPECT_NEAR(h.y, 0.0f, 1e-6f);
  HS_EXPECT_NEAR(h.z, 1.0f, 1e-6f);

  const math::Vector TANGENT(1, 0, 0);
  h = blinn_phong_half(UP, TANGENT);
  const math::Vector light =
      (UP + TANGENT * BLINN_PHONG_TANGENT_TILT).normalized();
  HS_EXPECT_NEAR(h.length(), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::dot(h, UP), math::dot(h, light), 1e-6f);
  HS_EXPECT_NEAR(math::dot(math::cross(UP, light), h), 0.0f, 1e-6f);
  HS_EXPECT_GT(h.x, 0.0f);
}

/**
 * @brief The metallic Blinn-Phong factor is the ambient floor plus the
 *        weighted sum of a half-Lambert diffuse, a specular lobe peaking at
 *        n·h = 1, and a Fresnel rim peaking at grazing view.
 */
inline void test_shade_blinn_phong() {
  const math::Vector UP(0, 0, 1);
  const math::Vector SIDE(1, 0, 0);
  const math::Vector DOWN(0, 0, -1);
  const auto term = [&](const math::Vector &view, const math::Vector &half,
                        float d, float s, float f) {
    return shade_blinn_phong(UP, view, half, d, s, f) - BLINN_PHONG_AMBIENT;
  };

  HS_EXPECT_NEAR(shade_blinn_phong(UP, UP, UP, 0.0f, 0.0f, 0.0f),
                 BLINN_PHONG_AMBIENT, 1e-6f);

  // Half-Lambert diffuse: (n·v / 2 + 1/2)^2.
  HS_EXPECT_NEAR(term(UP, UP, 1, 0, 0), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(term(SIDE, UP, 1, 0, 0), 0.25f, 1e-6f);
  HS_EXPECT_NEAR(term(DOWN, UP, 1, 0, 0), 0.0f, 1e-6f);

  // Specular (n·h)^BLINN_PHONG_SPECULAR_EXP, clamped at n·h = 0.
  const math::Vector U(0.6f, 0, 0.8f);
  HS_EXPECT_NEAR(term(UP, UP, 0, 1, 0), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(term(UP, U, 0, 1, 0), std::pow(0.8, BLINN_PHONG_SPECULAR_EXP),
                 1e-6f);
  HS_EXPECT_NEAR(term(UP, DOWN, 0, 1, 0), 0.0f, 1e-6f);

  // Fresnel rim: 1 at grazing view and from behind, 0 head-on.
  HS_EXPECT_NEAR(term(SIDE, UP, 0, 0, 1), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(term(UP, UP, 0, 0, 1), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(term(DOWN, UP, 0, 0, 1), 1.0f, 1e-6f);
  HS_EXPECT_GT(term(U, UP, 0, 0, 1), 0.0f);
  HS_EXPECT_LT(term(U, UP, 0, 0, 1), 1.0f);

  // The weighted terms superpose.
  const float WD = 0.5f, WS = 0.3f, WF = 0.2f;
  HS_EXPECT_NEAR(term(U, U, WD, WS, WF),
                 WD * term(U, U, 1, 0, 0) + WS * term(U, U, 0, 1, 0) +
                     WF * term(U, U, 0, 0, 1),
                 1e-6f);
}

// --- shade_mesh_topology (segue overload) -----------------------------------

/** @brief Palette stub encoding depth in red and palette identity in blue. */
struct StubPalette {
  int id = 0;
  float alpha = 1.0f;
  Color4 get(float t) const {
    return Color4(Pixel(static_cast<uint16_t>(std::round(t * 1000.f)), 0,
                        static_cast<uint16_t>(id)),
                  alpha);
  }
};

/** @brief Encodes remapped depth in the palette lookup and phase in green. */
struct StubSegue {
  float cover;
  float fill(float &t, float phase) const {
    const float coverage = cover * t * (1.0f - phase);
    t *= 0.5f;
    return coverage;
  }
  Color4 grade(Color4 c, float phase) const {
    c.color.g = static_cast<uint16_t>(phase * 1000.0f);
    return c;
  }
  float opacity(float phase) const { return phase; }
};

/** @brief Segue shading culls empty coverage and routes remapped depth and phase. */
inline void test_shade_mesh_topology_segue() {
  StubPalette palette;
  palette.id = 3;

  Fragment f;
  f.v1 = -0.5f;
  f.size = 1.0f;
  constexpr float PHASE = 0.375f;
  const auto culled =
      shade_mesh_topology(f, palette, 1.0f, StubSegue{0.0f}, PHASE);
  HS_EXPECT_NEAR(culled.alpha, 0.0f, 1e-6f);
  HS_EXPECT_EQ(culled.color.r, 0);

  const StubSegue pass{1.0f};
  Color4 out = shade_mesh_topology(f, palette, 1.0f, pass, PHASE);
  HS_EXPECT_EQ(out.color.r, 250);
  HS_EXPECT_EQ(out.color.b, 3);
  HS_EXPECT_EQ(out.color.g, 375);
  HS_EXPECT_NEAR(out.alpha, 0.5f * (1.0f - PHASE) * PHASE, 1e-6f);
  out = shade_mesh_topology(f, palette, 4.0f, pass, PHASE);
  HS_EXPECT_EQ(out.color.r, 500);
  HS_EXPECT_EQ(out.color.g, 375);
  HS_EXPECT_NEAR(out.alpha, (1.0f - PHASE) * PHASE, 1e-6f);
}

// --- shade_mesh_topology (direct non-segue overload) ------------------------

/** @brief Indexable bank of palette stubs, slot i carrying id i. */
struct StubPaletteBank {
  StubPalette pals[4];
  const StubPalette &operator[](int i) const { return pals[i]; }
};

/**
 * @brief Verifies the direct shade_mesh_topology overload: the resolved
 *        palette slot's color is returned with alpha overwritten by the
 *        opacity argument, regardless of the palette color's own alpha.
 */
inline void test_shade_mesh_topology_direct() {
  const uint16_t TOPOLOGY[] = {2};               // face 0 -> topology class 2
  std::array<int, 4> palette_idx = {0, 0, 3, 0}; // class 2 -> bank slot 3
  StubPaletteBank bank;
  for (int i = 0; i < 4; ++i)
    bank.pals[i].id = i;
  bank.pals[3].alpha = 0.25f;

  Fragment f;
  f.v1 = -0.5f;
  f.size = 1.0f; // fragment_edge_dist = 0.5
  f.v2 = 0.0f;   // face index 0

  Color4 out =
      shade_mesh_topology(f, TOPOLOGY, 1, bank, palette_idx, 1.0f, 0.6f);
  HS_EXPECT_EQ(out.color.r, 500);
  HS_EXPECT_EQ(out.color.b, 3);
  HS_EXPECT_NEAR(out.alpha, .6f, 1e-6f);
  out = shade_mesh_topology(f, TOPOLOGY, 1, bank, palette_idx, 4.f, .6f);
  HS_EXPECT_EQ(out.color.r, 1000);
  HS_EXPECT_EQ(out.color.b, 3);
}

/** @brief Two distinct baked ramps for face shader motion checks. */
struct FacePaletteTestFixture {
  alignas(std::max_align_t)
      uint8_t buffer[2 * BakedPalette::required_arena_bytes()];
  Arena arena{buffer, sizeof(buffer)};
  BakedPaletteStorage own;
  BakedPaletteStorage other;

  FacePaletteTestFixture() {
    Gradient own_source(
        {{0.0f, CPixel(0, 0, 0)}, {1.0f, CPixel(255, 255, 255)}});
    Gradient other_source(
        {{0.0f, CPixel(255, 0, 0)}, {1.0f, CPixel(0, 0, 255)}});
    own.bake(arena, own_source);
    other.bake(arena, other_source);
  }
};

/**
 * @brief Verifies FacePaletteShader's rendering defaults and edge-depth lookup.
 * @details A gradient palette makes the lookup visible: `scale` multiplies the
 *          inward depth `-v1`, a depth past the far end clamps to t=1, and an
 *          outward (positive v1) fragment clamps to t=0.
 */
inline void test_face_palette_shader_defaults() {
  FacePaletteTestFixture fixture;

  const Pixel dark = fixture.own.get_color_unit(0.0f);
  const Pixel mid = fixture.own.get_color_unit(0.5f);
  const Pixel light = fixture.own.get_color_unit(1.0f);
  HS_EXPECT_LT(dark.r, mid.r);
  HS_EXPECT_LT(mid.r, light.r);

  FacePaletteShader shader;
  shader.set_palette(&fixture.own.view());
  Fragment fragment;
  fragment.v1 = -0.5f;
  shader(math::Vector(), fragment);

  HS_EXPECT_EQ(fragment.color.color.r, mid.r);
  HS_EXPECT_EQ(fragment.color.color.g, mid.g);
  HS_EXPECT_EQ(fragment.color.color.b, mid.b);
  HS_EXPECT_NEAR(fragment.color.alpha, 1.0f, 1e-6f);

  // Half the depth at twice the scale samples the same entry.
  shader.scale = 2.0f;
  shader.set_alpha(0.25f);
  fragment.v1 = -0.25f;
  shader(math::Vector(), fragment);
  HS_EXPECT_EQ(fragment.color.color.r, mid.r);
  HS_EXPECT_NEAR(fragment.color.alpha, 0.25f, 1e-6f);

  fragment.v1 = -3.0f;
  shader(math::Vector(), fragment);
  HS_EXPECT_EQ(fragment.color.color.r, light.r);

  fragment.v1 = 0.5f;
  shader(math::Vector(), fragment);
  HS_EXPECT_EQ(fragment.color.color.r, dark.r);
}

/** @brief Face size and gain scale ramp depth, with zero scale on degenerate faces. */
inline void test_face_palette_shader_face_size() {
  FacePaletteTestFixture fixture;
  FacePaletteShader shader;
  shader.set_palette(&fixture.own.view());
  const auto sample = [&](float depth) {
    Fragment fragment;
    fragment.v1 = -depth;
    shader(math::Vector(), fragment);
    return fragment.color.color;
  };

  constexpr float SIZE = 0.25f;
  shader.set_face_size(SIZE);
  HS_EXPECT_EQ(sample(SIZE), fixture.own.get_color_unit(1.0f));
  const Pixel mid = sample(SIZE / 2);
  HS_EXPECT_EQ(mid, fixture.own.get_color_unit(0.5f));
  shader.set_face_size(SIZE, 2.0f);
  HS_EXPECT_EQ(sample(SIZE / 4), mid);

  for (float size : {0.0f, math::TOLERANCE}) {
    shader.set_face_size(size);
    HS_EXPECT_EQ(shader.scale, 0.0f);
    HS_EXPECT_EQ(sample(SIZE), fixture.own.get_color_unit(0.0f));
  }
}

/**
 * @brief Verifies FacePaletteShader's counterpart blend matches Color4::lerp
 *        from the counterpart ramp onto the face's own ramp at the same depth,
 *        and that a weight of 1 or a null palette yields the unblended face ramp.
 */
inline void test_face_palette_shader_counterpart() {
  FacePaletteTestFixture fixture;

  FacePaletteShader shader;
  shader.set_palette(&fixture.own.view());
  shader.set_counterpart(&fixture.other.view(), 0.3f);
  Fragment fragment;
  fragment.v1 = -0.4f;
  shader(math::Vector(), fragment);
  const Color4 expected =
      Color4(fixture.other.get_color_unit(0.4f))
          .lerp(Color4(fixture.own.get_color_unit(0.4f)), 0.3f);
  HS_EXPECT_EQ(fragment.color.color.r, expected.color.r);
  HS_EXPECT_EQ(fragment.color.color.g, expected.color.g);
  HS_EXPECT_EQ(fragment.color.color.b, expected.color.b);
  HS_EXPECT_NEAR(fragment.color.alpha, 1.0f, 1e-6f);

  const Pixel plain = fixture.own.get_color_unit(0.4f);
  shader.set_counterpart(&fixture.other.view(), 1.0f);
  shader(math::Vector(), fragment);
  HS_EXPECT_EQ(fragment.color.color.r, plain.r);
  HS_EXPECT_EQ(fragment.color.color.b, plain.b);

  shader.set_counterpart(&fixture.other.view(), 0.3f);
  shader(math::Vector(), fragment);
  HS_EXPECT_NE(fragment.color.color, plain);
  shader.set_counterpart(nullptr, 0.0f);
  shader(math::Vector(), fragment);
  HS_EXPECT_EQ(fragment.color.color.r, plain.r);
  HS_EXPECT_EQ(fragment.color.color.b, plain.b);
}

/** @brief Face shader motion terms act independently and can be cleared. */
inline void test_face_palette_shader_motion_and_resets() {
  FacePaletteTestFixture fixture;
  FacePaletteShader plain;
  plain.set_palette(&fixture.own.view());
  HS_EXPECT_FALSE(plain.moves());

  FacePaletteShader alpha = plain;
  alpha.set_alpha(.5f, .75f);
  HS_EXPECT_TRUE(alpha.moves());
  alpha.set_alpha(.25f);
  HS_EXPECT_FALSE(alpha.moves());
  Fragment held_alpha;
  held_alpha.v1 = -.4f;
  alpha(math::Vector(), held_alpha, 0.0f);
  HS_EXPECT_NEAR(held_alpha.color.alpha, .25f, 1e-6f);
  FacePaletteShader counterpart = plain;
  counterpart.set_counterpart(&fixture.other.view(), .25f, .75f);
  HS_EXPECT_TRUE(counterpart.moves());
  FacePaletteShader absent = plain;
  absent.set_counterpart(nullptr, .25f, .75f);
  HS_EXPECT_FALSE(absent.moves());
  FacePaletteShader blend = plain;
  blend.set_blend(&fixture.own.view(), &fixture.other.view(), .25f, .75f);
  HS_EXPECT_TRUE(blend.moves());
  blend.set_palette(&fixture.own.view());
  HS_EXPECT_FALSE(blend.moves());
  const Pixel expected = fixture.own.get_color_unit(.4f);
  for (float fraction : {0.0f, .25f, .5f, 1.0f}) {
    Fragment fragment;
    fragment.v1 = -.4f;
    blend(math::Vector(), fragment, fraction);
    HS_EXPECT_EQ(fragment.color.color, expected);
  }
}

/**
 * @brief Runs every shading test case.
 * @return The module's failure count.
 */
inline int run_shading_tests() {
  hs_test::ModuleFixture fixture("shading");

  HS_RUN(test_fragment_lerp_endpoints);
  HS_RUN(test_fragment_lerp_midpoint_carries_registers);
  HS_RUN(test_fragment_lerp_registers_leaves_pos_and_color_default);
  HS_RUN(test_fragment_edge_dist_normal);
  HS_RUN(test_fragment_edge_dist_degenerate_face);
  HS_RUN(test_mesh_topology_slot_in_range_wraps);
  HS_RUN(test_blinn_phong_half);
  HS_RUN(test_shade_blinn_phong);
  HS_RUN(test_shade_mesh_topology_segue);
  HS_RUN(test_shade_mesh_topology_direct);
  HS_RUN(test_face_palette_shader_defaults);
  HS_RUN(test_face_palette_shader_face_size);
  HS_RUN(test_face_palette_shader_counterpart);
  HS_RUN(test_face_palette_shader_motion_and_resets);

  return fixture.result();
}

} // namespace shading_tests
} // namespace hs_test
