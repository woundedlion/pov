/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "effects/Galaxies.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

// ---------------------------------------------------------------------------
// Galaxies: octahedral cores, spawn geometry and orbit physics.
// ---------------------------------------------------------------------------

/** @brief White-box accessor for Galaxies' spawn state and particle pool. */
struct GalaxiesWhiteBox {
  template <int W, int H> using FX = Galaxies<W, H>;

  static constexpr int NUM_GALAXIES = FX<1, 1>::NUM_GALAXIES;
  static constexpr float SPEED_JITTER = FX<1, 1>::SPEED_JITTER;
  static constexpr float INNER_RADIUS = FX<1, 1>::INNER_RADIUS;
  static constexpr float RING_RADIUS = FX<1, 1>::RING_RADIUS;
  static constexpr float ARM_JITTER = FX<1, 1>::ARM_JITTER;
  static constexpr float ARM_FADE_START = FX<1, 1>::ARM_FADE_START;
  static constexpr float ARM_FADE_END = FX<1, 1>::ARM_FADE_END;
  static constexpr float MIN_EMISSION_RATE = FX<1, 1>::MIN_EMISSION_RATE;
  static constexpr float MAX_EMISSION_RATE = FX<1, 1>::MAX_EMISSION_RATE;

  static float arm_azimuth(const auto &galaxy, float ring, float pitch) {
    return galaxy.phase - galaxy.spin * logf(ring / RING_RADIUS) / tanf(pitch);
  }

  static math::Vector at_ring(const auto &galaxy, float ring, float azimuth) {
    return galaxy.core * cosf(ring) +
           (galaxy.u * cosf(azimuth) + galaxy.w * sinf(azimuth)) * sinf(ring);
  }

  static float core_fade(float radius_fraction_sq) {
    return FX<1, 1>::core_fade(radius_fraction_sq);
  }

  template <int W, int H> static void emit(Galaxies<W, H> &fx, int galaxy) {
    fx.emit(fx.galaxies[galaxy], galaxy);
  }
  template <int W, int H>
  static const math::Vector &core(const Galaxies<W, H> &fx, int galaxy) {
    return fx.galaxies[galaxy].core;
  }
  template <int W, int H> static int arm(const Galaxies<W, H> &fx, int galaxy) {
    return fx.galaxies[galaxy].arm;
  }
  template <int W, int H> static auto &system(Galaxies<W, H> &fx) {
    return fx.particle_system;
  }
  template <int W, int H>
  static float orbit_speed(const Galaxies<W, H> &fx, const math::Vector &pos,
                           const math::Vector &outward, float ring) {
    return fx.orbit_speed(pos, outward, ring);
  }
  template <int W, int H>
  static float circular_orbit_speed(const Galaxies<W, H> &fx,
                                    const math::Vector &pos,
                                    const math::Vector &outward, float ring) {
    return fx.circular_orbit_speed(pos, outward, ring);
  }
  template <int W, int H> static void set_arms(Galaxies<W, H> &fx, int arms) {
    fx.params.arms = arms;
  }
  template <int W, int H>
  static void set_emission_rate(Galaxies<W, H> &fx, float rate) {
    fx.params.emission_rate = rate;
  }
  template <int W, int H> static void hide(Galaxies<W, H> &fx) {
    fx.params.alpha = 0.0f;
  }
  template <int W, int H> static void render(Galaxies<W, H> &fx) {
    Canvas canvas(fx);
    fx.draw_particles(canvas);
  }
  template <int W, int H> static auto &galaxy(Galaxies<W, H> &fx, int index) {
    return fx.galaxies[index];
  }
  template <int W, int H>
  static void set_pitch(Galaxies<W, H> &fx, float pitch) {
    fx.params.arm_pitch = pitch;
  }
  template <int W, int H> static float arm_spin(const Galaxies<W, H> &fx) {
    return fx.params.arm_spin;
  }
  static float alpha(uint16_t seed, float age, float arm) {
    return FX<1, 1>::particle_alpha(seed, age, arm);
  }
  static Color4 color(uint16_t seed) { return FX<1, 1>::star_color(seed); }
  template <int W, int H>
  static float density(const Galaxies<W, H> &fx, int index,
                       const math::Vector &position) {
    const auto &galaxy = fx.galaxies[index];
    return fx.arm_density(position, galaxy, math::dot(position, galaxy.core),
                          1.0f / tanf(fx.params.arm_pitch));
  }
};

/** @brief Core opacity rises monotonically and symmetrically. */
inline void test_galaxies_core_fade() {
  using WB = GalaxiesWhiteBox;
  HS_EXPECT_EQ(WB::core_fade(-1.0f), 0.0f);
  HS_EXPECT_EQ(WB::core_fade(0.0f), 0.0f);
  HS_EXPECT_EQ(WB::core_fade(1.0f), 1.0f);
  HS_EXPECT_EQ(WB::core_fade(2.0f), 1.0f);
  HS_EXPECT_NEAR(WB::core_fade(0.5f), 0.5f, 1e-7f);
  float previous = 0.0f;
  for (int i = 0; i <= 1000; ++i) {
    const float t = static_cast<float>(i) / 1000.0f;
    const float actual = WB::core_fade(t);
    HS_EXPECT_GE(actual, previous);
    HS_EXPECT_GE(actual, 0.0f);
    HS_EXPECT_NEAR(actual + WB::core_fade(1.0f - t), 1.0f, 1e-6f);
    HS_EXPECT_LE(actual, 1.0f);
    previous = actual;
  }
}

/** @brief Successive galaxies reverse both stellar orbits and arm rotation. */
inline void test_galaxies_alternate_orbits_and_arm_spin() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  WB::set_emission_rate(fx, 1.0f);
  auto &ps = WB::system(fx);
  for (int g = 0; g < WB::NUM_GALAXIES; ++g) {
    auto &galaxy = WB::galaxy(fx, g);
    galaxy.phase = 0.01f;
    galaxy.emission_credit = 0.0f;
    ps.emitters[g](ps);
    HS_EXPECT_EQ(ps.active(), g + 1);
    const float direction = (g & 1) ? -1.0f : 1.0f;
    const auto &particle = ps.pool[g];
    const float orbit = math::dot(
        math::cross(galaxy.core, particle.get_position()), particle.velocity);
    HS_EXPECT(orbit * direction > 0.0f,
              "stellar orbit follows alternating direction");
    const float expected_phase = fmodf(
        0.01f + WB::arm_spin(fx) * direction + math::TWO_PI_F, math::TWO_PI_F);
    HS_EXPECT_NEAR(galaxy.phase, expected_phase, 1e-6f);
  }

  auto &reverse = WB::galaxy(fx, 1);
  reverse.phase = std::nextafter(WB::arm_spin(fx), 0.0f);
  ps.emitters[1](ps);
  HS_EXPECT_EQ(reverse.phase, 0.0f);
}

/** @brief Every galaxy has the same mix: mostly white stars, sparse accents. */
inline void test_galaxies_star_color_mix() {
  std::array<int, 4> first_mix{};
  for (int galaxy = 0; galaxy < GalaxiesWhiteBox::NUM_GALAXIES; ++galaxy) {
    int white = 0;
    int blue = 0;
    int red = 0;
    int yellow = 0;
    for (int seed = 0; seed < 256; ++seed) {
      const auto color =
          GalaxiesWhiteBox::color(static_cast<uint16_t>((seed << 8) | galaxy));
      HS_EXPECT_EQ(color.alpha, 1.0f);
      if (color.color.r == color.color.g && color.color.g == color.color.b)
        ++white;
      else if (color.color.b > color.color.g && color.color.g > color.color.r)
        ++blue;
      else if (color.color.r > color.color.g && color.color.g > color.color.b) {
        if (2u * color.color.g > color.color.r)
          ++yellow;
        else
          ++red;
      } else
        HS_EXPECT(false, "star is white, blue, red or pale yellow");
    }
    HS_EXPECT_GE(white * 4, 3 * 256);
    HS_EXPECT_GT(blue, 0);
    HS_EXPECT_GT(red, 0);
    HS_EXPECT_GT(yellow, 0);
    const std::array<int, 4> mix{white, blue, red, yellow};
    if (galaxy == 0)
      first_mix = mix;
    HS_EXPECT_TRUE(mix == first_mix);
  }
}

/** @brief A white star remains neutral while fading with age. */
inline void test_galaxies_white_star_stays_white() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  HS_EXPECT_EQ(fx.updateParameter("Black Hole", 1.0f), ParamSetResult::APPLIED);
  constexpr float PITCH = 0.5f;
  WB::set_pitch(fx, PITCH);
  auto &ps = WB::system(fx);
  const auto &galaxy = WB::galaxy(fx, 0);
  constexpr float RING = 0.35f;
  const float angle = WB::arm_azimuth(galaxy, RING, PITCH);
  int white_seed = -1;
  for (int k = 0; k < 256 && white_seed < 0; ++k) {
    const auto seed = static_cast<uint16_t>(((0xc0 + k) & 0xff) << 8);
    const auto color = WB::color(seed);
    if (color.color.r == color.color.g && color.color.g == color.color.b)
      white_seed = seed;
  }
  HS_EXPECT(white_seed >= 0, "galaxy 0 has a white star seed");
  if (white_seed < 0)
    return;
  ps.spawn(WB::at_ring(galaxy, RING, angle), math::Vector(),
           static_cast<uint16_t>(white_seed));
  std::array<std::array<uint64_t, 3>, 3> colors{};
  const float AGES[] = {
      WB::ARM_FADE_START / 3, (WB::ARM_FADE_START + WB::ARM_FADE_END) / 2,
      WB::ARM_FADE_START + (WB::ARM_FADE_END - WB::ARM_FADE_START) * 0.9f};
  for (int stage = 0; stage < 3; ++stage) {
    ps.pool[0].life = ps.max_life - AGES[stage];
    WB::render(fx);
    fx.advance_display();
    for (int y = 0; y < DEFAULT_H; ++y)
      for (int x = 0; x < DEFAULT_W; ++x) {
        const Pixel &pixel = fx.get_pixel(x, y);
        colors[stage][0] += pixel.r;
        colors[stage][1] += pixel.g;
        colors[stage][2] += pixel.b;
      }
    HS_EXPECT(colors[stage][0] > 0, "star is visible");
  }
  for (const auto &color : colors) {
    HS_EXPECT_EQ(color[0], color[1]);
    HS_EXPECT_EQ(color[1], color[2]);
  }
  HS_EXPECT_GT(colors[0][0], colors[1][0]);
  HS_EXPECT_GT(colors[1][0], colors[2][0]);
}

/** @brief The core toggle removes glow and the black core attenuates stars. */
inline void test_galaxies_black_hole_core_toggle() {
  reset_globals();
  Galaxies<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  HS_REQUIRED_PARAM(toggle, fx, "Black Hole");
  HS_EXPECT(toggle->is_bool(), "Black Hole is a toggle");
  HS_EXPECT_EQ(toggle->get(), 0.0f);

  uint64_t original_energy = 0;
  for (int mode : {0, 1, 0}) {
    HS_EXPECT_EQ(fx.updateParameter("Black Hole", static_cast<float>(mode)),
                 ParamSetResult::APPLIED);
    GalaxiesWhiteBox::render(fx);
    fx.advance_display();
    uint64_t center_energy = 0;
    uint64_t rim_energy = 0;
    for (int y = 0; y < DEFAULT_H; ++y) {
      for (int x = 0; x < DEFAULT_W; ++x) {
        const math::Vector position =
            math::pixel_to_vector<DEFAULT_W, DEFAULT_H>(x, y);
        const float distance = acosf(hs::clamp(position.x, -1.0f, 1.0f));
        const Pixel &pixel = fx.get_pixel(x, y);
        const uint64_t energy = pixel.r + pixel.g + pixel.b;
        if (distance < 0.025f)
          center_energy += energy;
        if (distance > 0.045f && distance < 0.075f)
          rim_energy += energy;
      }
    }
    if (mode == 1) {
      HS_EXPECT_EQ(center_energy, 0u);
      HS_EXPECT_EQ(rim_energy, 0u);
    } else {
      HS_EXPECT(center_energy > 0, "glowing core lights the center");
      if (original_energy != 0)
        HS_EXPECT_EQ(center_energy, original_energy);
      original_energy = center_energy;
    }
  }
  HS_EXPECT_EQ(fx.updateParameter("Black Hole", 1.0f), ParamSetResult::APPLIED);
  auto &particles = GalaxiesWhiteBox::system(fx);
  const auto &galaxy = GalaxiesWhiteBox::galaxy(fx, 0);
  particles.spawn(galaxy.core, {}, 0xc000);
  HS_EXPECT_EQ(particles.active(), 1u);
  particles.pool[0].life = particles.max_life - 700;
  uint64_t star_energy[2]{};
  for (int sample = 0; sample < 2; ++sample) {
    const float ring = sample == 0 ? 0.04f : 0.12f;
    particles.pool[0].set_position(galaxy.core * cosf(ring) +
                                   galaxy.u * sinf(ring));
    GalaxiesWhiteBox::render(fx);
    fx.advance_display();
    star_energy[sample] = frame_energy<DEFAULT_W, DEFAULT_H>(fx);
    HS_EXPECT_GT(star_energy[sample], 0u);
  }
  const double ratio = static_cast<double>(star_energy[0]) / star_energy[1];
  std::printf("  black-hole star near=%llu far=%llu ratio=%.6f\n",
              static_cast<unsigned long long>(star_energy[0]),
              static_cast<unsigned long long>(star_energy[1]), ratio);
  // Dimmed near the black core but not culled.
  constexpr double MAX_NEAR_FAR_RATIO = 0.9;
  HS_EXPECT_GT(ratio, 0.0);
  HS_EXPECT_LT(ratio, MAX_NEAR_FAR_RATIO);
}

/** @brief Stars span logarithmic arms with tangential orbital velocities. */
inline void test_galaxies_spawn_along_spiral_with_orbital_velocity() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<SMALL_W, SMALL_H> fx;
  fx.init();
  WB::set_arms(fx, 3);
  constexpr float PITCH = 0.5f;
  WB::set_pitch(fx, PITCH);

  const auto &ps = WB::system(fx);
  HS_EXPECT_EQ(WB::NUM_GALAXIES, Solids::Octahedron::NUM_VERTS);
  int radial_bins[4] = {};
  for (int sample = 0; sample < 600; ++sample) {
    const int g = sample % WB::NUM_GALAXIES;
    const int before = WB::arm(fx, g);
    const uint16_t index = ps.active();
    WB::emit(fx, g);
    HS_EXPECT_EQ(static_cast<int>(ps.active()), index + 1);
    HS_EXPECT_EQ(WB::arm(fx, g), (before + 1) % 3);

    const auto &p = ps.pool[index];
    const math::Vector &core = WB::core(fx, g);
    HS_EXPECT_NEAR(math::dot(core, Solids::Octahedron::vertices[g]), 1.0f,
                   1e-5f);
    HS_EXPECT_EQ(static_cast<int>(p.color_seed & 0xff), g);
    HS_EXPECT_NEAR(p.get_position().magnitude(), 1.0f, 1e-4f);

    const float ring =
        acosf(hs::clamp(math::dot(p.get_position(), core), -1.0f, 1.0f));
    HS_EXPECT_GE(ring, WB::INNER_RADIUS - 1e-3f);
    HS_EXPECT_LE(ring, WB::RING_RADIUS + 1e-3f);
    const float BIN_WIDTH = (WB::RING_RADIUS - WB::INNER_RADIUS) / 4.0f;
    ++radial_bins[hs::clamp(
        static_cast<int>((ring - WB::INNER_RADIUS) / BIN_WIDTH), 0, 3)];
    const auto &galaxy = WB::galaxy(fx, g);
    const float azimuth = atan2f(math::dot(p.get_position(), galaxy.w),
                                 math::dot(p.get_position(), galaxy.u));
    const float expected = WB::arm_azimuth(galaxy, ring, PITCH) +
                           2.0f * math::PI_F * galaxy.arm / 3;
    const float error =
        atan2f(sinf(azimuth - expected), cosf(azimuth - expected));
    const float spread = 1.0f - 0.9f * (p.color_seed >> 8) / 255.0f;
    HS_EXPECT_LE(fabsf(error), WB::ARM_JITTER * spread + 0.005f);

    // Tangent to the sphere and perpendicular to the core direction: a pure
    // orbit about the core, with no radial component.
    HS_EXPECT_NEAR(math::dot(p.velocity, p.get_position()), 0.0f, 1e-4f);
    HS_EXPECT_NEAR(math::dot(p.velocity, core), 0.0f, 1e-4f);
    const math::Vector outward =
        (p.get_position() * math::dot(p.get_position(), core) - core)
            .normalized();
    const float target_speed =
        WB::orbit_speed(fx, p.get_position(), outward, ring);
    const float speed = p.velocity.magnitude();
    HS_EXPECT_GE(speed, target_speed * (1.0f - WB::SPEED_JITTER) - 1e-5f);
    HS_EXPECT_LE(speed, target_speed * (1.0f + WB::SPEED_JITTER) + 1e-5f);
  }
  for (const int count : radial_bins)
    HS_EXPECT_GE(count, 100);
}

/** @brief The circular orbit speed balances the inward pull the particle
 *  physics applies. */
inline void test_galaxies_orbit_speed_balances_attractor_pull() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<SMALL_W, SMALL_H> fx;
  fx.init();
  auto &ps = WB::system(fx);
  ps.emitters.clear();
  ps.friction = 1.0f;
  ps.motion_cap = math::RADIANS_PER_COLUMN<SMALL_W>;
  constexpr int RINGS = 8;
  struct Launch {
    math::Vector position;
    math::Vector outward;
    float ring;
  };
  std::vector<Launch> launches;
  for (int g = 0; g < WB::NUM_GALAXIES; ++g) {
    const auto &galaxy = WB::galaxy(fx, g);
    for (int i = 0; i < RINGS; ++i) {
      const float target =
          WB::INNER_RADIUS +
          (WB::RING_RADIUS - WB::INNER_RADIUS) * i / (RINGS - 1);
      ps.spawn(WB::at_ring(galaxy, target, 0.7f * i), math::Vector(),
               static_cast<uint16_t>(g));
      const math::Vector position = ps.pool[ps.active() - 1].get_position();
      const float cos_ring = math::dot(position, galaxy.core);
      launches.push_back({position,
                          (position * cos_ring - galaxy.core).normalized(),
                          acosf(cos_ring)});
    }
  }
  {
    Canvas canvas(fx);
    ps.step(canvas);
  }
  HS_EXPECT_EQ(static_cast<size_t>(ps.active()), launches.size());
  if (static_cast<size_t>(ps.active()) != launches.size())
    return;
  for (size_t i = 0; i < launches.size(); ++i) {
    HS_CONTEXT("launch", static_cast<int>(i));
    const auto &[position, outward, ring] = launches[i];
    const float inward = -math::dot(ps.pool[i].velocity, outward);
    HS_EXPECT_GT(inward, 0.0f);
    const float speed = WB::circular_orbit_speed(fx, position, outward, ring);
    HS_EXPECT_NEAR(speed * speed / (inward * tanf(ring)), 1.0f, 0.01f);
  }
}

/** @brief A rotating spiral lights young stars; old and between-arm stars share
 *  one faint background. */
inline void test_galaxies_arm_contrast_and_age_fade() {
  using WB = GalaxiesWhiteBox;
  constexpr float BACKGROUND_CEILING = 0.05f;
  reset_globals();
  Galaxies<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  constexpr float PITCH = 0.5f;
  WB::set_pitch(fx, PITCH);
  for (int arms : {1, 2, 4, 8}) {
    WB::set_arms(fx, arms);
    for (int g = 0; g < WB::NUM_GALAXIES; ++g) {
      auto &galaxy = WB::galaxy(fx, g);
      for (float ring : {0.18f, 0.35f, 0.54f}) {
        const float angle = WB::arm_azimuth(galaxy, ring, PITCH);
        const math::Vector position = WB::at_ring(galaxy, ring, angle);
        const float on_arm = WB::density(fx, g, position);
        HS_EXPECT_GE(on_arm, 0.99f);
        const float background =
            WB::alpha(0xff00, WB::ARM_FADE_END + 50, on_arm);
        HS_EXPECT_GT(background, 0.0f);
        HS_EXPECT_LE(background, BACKGROUND_CEILING);
        HS_EXPECT_GE(WB::alpha(0xff00, WB::ARM_FADE_START / 3, on_arm),
                     10.0f * background);
        HS_EXPECT_NEAR(
            WB::alpha(0xff00, (WB::ARM_FADE_START + WB::ARM_FADE_END) / 2,
                      on_arm),
            (WB::alpha(0xff00, WB::ARM_FADE_START / 3, on_arm) + background) *
                0.5f,
            1e-5f);
        galaxy.phase += math::PI_F / arms;
        const float between_arms = WB::density(fx, g, position);
        HS_EXPECT_NEAR(between_arms, 0.0f, 1e-5f);
        HS_EXPECT_NEAR(WB::alpha(0xff00, WB::ARM_FADE_START / 3, between_arms),
                       background, 1e-5f);
        HS_EXPECT_GT(WB::alpha(0, WB::ARM_FADE_START / 3, between_arms), 0.0f);
        HS_EXPECT_LT(WB::alpha(0, WB::ARM_FADE_START / 3, between_arms),
                     background);
        galaxy.phase -= math::PI_F / arms;
      }
    }
  }
  HS_EXPECT_LE(WB::alpha(0xff00, WB::ARM_FADE_START / 3, 0.7f) /
                   WB::alpha(0xff00, WB::ARM_FADE_START / 3, 1.0f),
               WB::alpha(0, WB::ARM_FADE_START / 3, 0.7f) /
                   WB::alpha(0, WB::ARM_FADE_START / 3, 1.0f));
}

/** @brief Arm Sharpness narrows or widens each arm's cosine lobe; 0 is flat. */
inline void test_galaxies_arm_sharpness() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  HS_REQUIRED_PARAM(sharpness, fx, "Arm Sharpness");
  constexpr float PITCH = 0.5f;
  WB::set_pitch(fx, PITCH);
  for (int arms : {1, 2, 5}) {
    WB::set_arms(fx, arms);
    auto &galaxy = WB::galaxy(fx, 0);
    const float RING = 0.35f;
    const float angle =
        WB::arm_azimuth(galaxy, RING, PITCH) + math::PI_F / (3.0f * arms);
    const math::Vector position = WB::at_ring(galaxy, RING, angle);
    HS_EXPECT_EQ(fx.updateParameter("Arm Sharpness", 1.0f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_NEAR(WB::density(fx, 0, position), 0.5f, 1e-2f);
    HS_EXPECT_EQ(fx.updateParameter("Arm Sharpness", 0.5f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_NEAR(WB::density(fx, 0, position), cosf(math::PI_F / 6.0f),
                   1e-2f);
    HS_EXPECT_EQ(fx.updateParameter("Arm Sharpness", 2.0f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_NEAR(WB::density(fx, 0, position), 0.0f, 1e-5f);
    HS_EXPECT_EQ(fx.updateParameter("Arm Sharpness", 0.0f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_NEAR(WB::density(fx, 0, position), 1.0f, 1e-5f);
  }
}

/** @brief Emission consumes whole credits and discards births while full. */
inline void test_galaxies_emission_rate_and_capacity() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<SMALL_W, SMALL_H> fx;
  fx.init();
  HS_REQUIRED_PARAM(rate, fx, "Emission Rate");
  HS_EXPECT_EQ(rate->min, WB::MIN_EMISSION_RATE);
  HS_EXPECT_EQ(rate->max, WB::MAX_EMISSION_RATE);

  auto &ps = WB::system(fx);
  auto &galaxy = WB::galaxy(fx, 0);
  galaxy.emission_credit = 0.0f;
  galaxy.phase = 0.0f;
  galaxy.spin = 1.0f;
  WB::set_emission_rate(fx, 2.5f);
  ps.emitters[0](ps);
  HS_EXPECT_EQ(ps.active(), 2);
  HS_EXPECT_EQ(galaxy.emission_credit, 0.5f);
  HS_EXPECT_NEAR(galaxy.phase, WB::arm_spin(fx), 1e-6f);
  ps.emitters[0](ps);
  HS_EXPECT_EQ(ps.active(), 5);
  HS_EXPECT_EQ(galaxy.emission_credit, 0.0f);
  HS_EXPECT_NEAR(galaxy.phase, 2.0f * WB::arm_spin(fx), 1e-6f);

  WB::set_emission_rate(fx, 4.0f);
  ps.emitters[0](ps);
  HS_EXPECT_EQ(ps.active(), 9);
  HS_EXPECT_EQ(fx.updateParameter("Emission Rate", 10.0f),
               ParamSetResult::APPLIED);
  ps.emitters[0](ps);
  HS_EXPECT_EQ(ps.active(), 13);
  HS_EXPECT_EQ(galaxy.emission_credit, 0.0f);

  const int capacity = static_cast<int>(ps.pool.capacity());
  for (int i = ps.active(); i < capacity; ++i)
    WB::emit(fx, 0);
  HS_EXPECT_EQ(ps.active(), capacity);
  galaxy.emission_credit = 0.5f;
  WB::set_emission_rate(fx, 4.0f);
  for (int i = 0; i < 8; ++i)
    ps.emitters[0](ps);
  HS_EXPECT_EQ(ps.active(), capacity);
  HS_EXPECT_EQ(galaxy.emission_credit, 0.5f);

  for (int i = 0; i < capacity; ++i)
    ps.pool[i].life = 0;
  Canvas canvas(fx);
  ps.step(canvas);
  HS_EXPECT_EQ(ps.active(), 0);
  HS_EXPECT_EQ(fx.updateParameter("Emission Rate", 0.0f),
               ParamSetResult::APPLIED);
  ps.emitters[0](ps);
  HS_EXPECT_EQ(ps.active(), 0);
  HS_EXPECT_NEAR(galaxy.emission_credit, 0.5f + WB::MIN_EMISSION_RATE, 1e-6f);
}

/** @brief Raising emission on a saturated pool sustains every galaxy. */
inline void test_galaxies_share_free_slots() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  WB::hide(fx);
  auto &ps = WB::system(fx);
  const int CAPACITY = static_cast<int>(ps.pool.capacity());
  WB::set_emission_rate(fx, 2.5f);
  for (int frame = 0; frame <= 2 * ps.max_life; ++frame) {
    if (frame == ps.max_life) {
      HS_EXPECT_GE(ps.active(), CAPACITY * 9 / 10);
      WB::set_emission_rate(fx, WB::MAX_EMISSION_RATE);
    }
    draw_pinned_frame(fx, frame);
  }
  for (int g = 0; g < WB::NUM_GALAXIES; ++g) {
    int live = 0;
    for (int i = 0; i < ps.active(); ++i)
      live += (ps.pool[i].color_seed & 0xff) == g;
    HS_EXPECT_GE(live, CAPACITY / (2 * WB::NUM_GALAXIES));
  }
  HS_EXPECT_EQ(ps.dropped_spawns(), 0u);
}

/** @brief Packed stellar orbits stay within an eighth-column of float orbits. */
inline void test_galaxies_packed_orbits_match_float() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  HS_EXPECT_EQ(fx.updateParameter("Orbit Spd", 0.0124f),
               ParamSetResult::APPLIED);
  auto &packed = WB::system(fx);
  packed.emitters.clear();
  packed.motion_cap = 0.0372f;
  packed.max_life = 801;
  static uint8_t storage[16384];
  Arena arena(storage, sizeof(storage));
  Animation::ParticleSystem<DEFAULT_W, 96, 1, 1, 6, true> full;
  full.init(arena, packed.friction, packed.gravity, 801);
  full.motion_cap = packed.motion_cap;
  for (const auto &a : packed.attractors)
    full.add_attractor(a.position, a.strength, a.kill_radius, a.event_horizon,
                       sqrtf(a.softening_sq));
  for (int i = 0; i < 96; ++i) {
    const int owner = i % WB::NUM_GALAXIES;
    const auto &galaxy = WB::galaxy(fx, owner);
    const float ring = 0.18f + 0.02f * (i / WB::NUM_GALAXIES);
    const float angle = math::TWO_PI_F * (i / WB::NUM_GALAXIES) / 16.0f;
    const math::Vector radial = galaxy.u * cosf(angle) + galaxy.w * sinf(angle);
    const math::Vector position =
        galaxy.core * cosf(ring) + radial * sinf(ring);
    const math::Vector tangent = math::cross(galaxy.core, radial);
    const float speed =
        WB::orbit_speed(fx, position, math::cross(tangent, position), ring);
    packed.spawn(position, tangent * (speed * galaxy.spin),
                 static_cast<uint16_t>(owner));
    const auto &p = packed.pool[i];
    full.spawn(p.get_position(), p.velocity, p.color_seed);
  }
  Canvas canvas(fx);
  float max_angle_error = 0.0f;
  for (int frame = 0; frame < 800; ++frame) {
    full.step(canvas);
    packed.step(canvas);
    HS_EXPECT_EQ(full.active(), 96);
    HS_EXPECT_EQ(packed.active(), 96);
    for (int i = 0; i < packed.active(); ++i) {
      const auto &p = packed.pool[i];
      const math::Vector a = p.get_position();
      const math::Vector b = full.pool[i].get_position();
      const float error =
          atan2f(math::cross(a, b).magnitude(), math::dot(a, b));
      HS_EXPECT(std::isfinite(error) && std::isfinite(p.velocity.magnitude()),
                "orbit remains finite");
      HS_EXPECT_NEAR(a.magnitude(), 1.0f, 3e-7f);
      HS_EXPECT_NEAR(math::dot(a, p.velocity), 0.0f,
                     2.0f * std::numeric_limits<float>::epsilon() *
                         p.velocity.magnitude());
      max_angle_error = std::max(max_angle_error, error);
    }
  }
  std::printf("packed orbit maximum angular error: %.9g rad\n",
              max_angle_error);
  HS_EXPECT_LE(max_angle_error, math::RADIANS_PER_COLUMN<DEFAULT_W> / 8.0f);
}

/** @brief Live particle telemetry follows births and deaths with alpha zero. */
inline void test_galaxies_live_particle_count() {
  using WB = GalaxiesWhiteBox;
  reset_globals();
  Galaxies<SMALL_W, SMALL_H> fx;
  fx.init();
  HS_REQUIRED_PARAM(count, fx, "Particles");
  HS_EXPECT(count->readonly, "Particles telemetry is read-only");
  HS_EXPECT_EQ(count->min, 0.0f);
  HS_EXPECT_EQ(count->max, static_cast<float>(WB::system(fx).pool.capacity()));
  HS_EXPECT_EQ(count->get(), 0.0f);
  {
    HS_CONTEXT("client writes cannot replace live particle count");
    HS_EXPECT_EQ(fx.updateParameter("Particles", 100.0f),
                 ParamSetResult::READONLY);
  }
  WB::hide(fx);
  constexpr float RATE = 4.0f;
  WB::set_emission_rate(fx, RATE);
  for (int g = 0; g < WB::NUM_GALAXIES; ++g)
    WB::galaxy(fx, g).emission_credit = 0.0f;
  for (int frame = 0; frame < 2; ++frame) {
    pin_frame_clock(frame);
    fx.draw_frame();
    HS_EXPECT_EQ(count->get(),
                 static_cast<float>(WB::NUM_GALAXIES) * RATE * (frame + 1));
    fx.advance_display();
  }
  auto &ps = WB::system(fx);
  for (int i = 0; i < ps.active(); ++i)
    ps.pool[i].life = 1;
  pin_frame_clock(2);
  fx.draw_frame();
  HS_EXPECT_EQ(count->get(), static_cast<float>(WB::NUM_GALAXIES) * RATE);
  fx.advance_display();
}

} // namespace hs_test::effects_tests
