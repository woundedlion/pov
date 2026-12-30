/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Unit tests for the host platform, test harness, debug telemetry and timers.
 */
#pragma once

#include "core/platform/platform.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/fd_capture_util.h"

#include <array>
#include <algorithm>
#include <cmath>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <string_view>
#include <vector>
#include <numbers>

namespace hs_test {
namespace platform_tests {

static_assert(hs::clamp(-1, 2, 0) == 2, "inverted int bounds resolve to lo");
static_assert(hs::clamp(3, 2, 0) == 2, "inverted int bounds resolve to lo");

inline constexpr double TWO_PI = 2.0 * std::numbers::pi;

/**
 * @brief Pins sin8's FastLED cardinal anchors and true-sine error below 4 LSB.
 * @details The full-period error sweep bounds the approximation; it does not
 *          pin every LUT output bit-for-bit.
 */
inline void test_sin8_golden() {
  // Exact anchors (FastLED sin8_C).
  HS_EXPECT_EQ(sin8(0), 128);
  HS_EXPECT_EQ(sin8(64), 255); // quarter cycle -> peak
  HS_EXPECT_EQ(sin8(128), 128);
  HS_EXPECT_EQ(sin8(192), 1); // three-quarter -> trough

  int max_err = 0;
  for (int t = 0; t < 256; ++t) {
    double truth = 128.0 + 127.0 * std::sin(TWO_PI * t / 256.0);
    int err = std::abs(static_cast<int>(sin8(static_cast<uint8_t>(t))) -
                       static_cast<int>(std::lround(truth)));
    if (err > max_err)
      max_err = err;
  }
  HS_EXPECT_LT(max_err, 4);
}

/**
 * @brief Pins sin16's FastLED anchors and sampled true-sine error below 227 LSB.
 * @details The sweep samples every third input across the period; it does not
 *          pin every LUT output bit-for-bit.
 */
inline void test_sin16_golden() {
  // Exact anchors traced through sin16_C.
  HS_EXPECT_EQ(sin16(0), 0);
  HS_EXPECT_EQ(sin16(8192), 23170);   // 45 deg
  HS_EXPECT_EQ(sin16(16384), 32645);  // 90 deg (LUT peak, just under 32767)
  HS_EXPECT_EQ(sin16(32768), 0);      // 180 deg
  HS_EXPECT_EQ(sin16(49152), -32645); // 270 deg

  int max_err = 0;
  for (int t = 0; t < 65536; t += 3) {
    double truth = 32767.0 * std::sin(TWO_PI * t / 65536.0);
    int err = std::abs(static_cast<int>(sin16(static_cast<uint16_t>(t))) -
                       static_cast<int>(std::lround(truth)));
    if (err > max_err)
      max_err = err;
  }
  HS_EXPECT_LT(max_err, 227);
}

/**
 * @brief Verifies scale8/scale16 implement FastLED's SCALE8_FIXED fades at the
 *        full-scale, half-scale, and zero corners.
 * @details The fades are (i*(1+sc))>>8 and (i*(1+sc))>>16, so a full scale
 *          (sc==max) is the identity.
 */
inline void test_scale_golden() {
  HS_EXPECT_EQ(scale8(255, 255), 255); // 255*256>>8 — full scale is identity
  HS_EXPECT_EQ(scale8(255, 128), 128); // 255*129>>8
  HS_EXPECT_EQ(scale8(128, 255), 128); // 128*256>>8
  HS_EXPECT_EQ(scale8(200, 100), 78);  // 200*101>>8
  HS_EXPECT_EQ(scale8(1, 255), 1);     // 1*256>>8
  HS_EXPECT_EQ(scale8(0, 255), 0);
  HS_EXPECT_EQ(scale8(128, 128), 64);

  HS_EXPECT_EQ(scale16(65535, 65535), 65535); // full scale is identity
  HS_EXPECT_EQ(scale16(65535, 32768), 32768); // 65535*32769>>16
  HS_EXPECT_EQ(scale16(32768, 65535), 32768); // 32768*65536>>16
  HS_EXPECT_EQ(scale16(1000, 5000), 76);      // 1000*5001>>16
  HS_EXPECT_EQ(scale16(0, 65535), 0);
}

/**
 * @brief Verifies FastLED map8(in, start, end) semantics.
 * @details map8 maps the FULL 0..255 input onto [start, end] via scale8, so
 *          every input stays in range. Confirms the floor/ceil endpoints and
 *          that the mapping is monotone non-decreasing.
 */
inline void test_map8_fastled_semantics() {
  HS_EXPECT_EQ(map8(0, 100, 140), 100);   // input floor -> rangeStart
  HS_EXPECT_EQ(map8(255, 100, 140), 140); // input ceil  -> rangeEnd
  // Every input stays inside [start, end] and is monotone non-decreasing.
  int prev = -1;
  for (int in = 0; in <= 255; ++in) {
    uint8_t out = map8(static_cast<uint8_t>(in), 100, 140);
    HS_EXPECT_GE(out, 100);
    HS_EXPECT_LE(out, 140);
    HS_EXPECT_GE(out, prev);
    prev = out;
  }
}

/**
 * @brief Verifies map() returns the output-range midpoint on a degenerate
 *        input range.
 * @details Teensyduino's map() guards in_max == in_min and returns
 *          out_min + (out_max - out_min) / 2, so the host must match that
 *          rather than SIGFPE; normal mapping still holds.
 */
inline void test_map_degenerate_range() {
  HS_EXPECT_EQ(map(5, 10, 10, 0, 100), 50); // in_min == in_max -> midpoint
  HS_EXPECT_EQ(map(42, 7, 7, 3, 9), 6);
  HS_EXPECT_EQ(map(0, 4, 4, 10, -10), 0);  // descending output range
  HS_EXPECT_EQ(map(5, 0, 10, 0, 100), 50); // normal mapping still correct
}

/**
 * @brief Verifies map() rounds to nearest and extrapolates linearly, as the
 *        device does.
 * @details Teensyduino's map() biases the numerator by half the input range
 *          before a truncating divide and then corrects the sign outside the
 *          input range; Arduino's traditional truncating map() differs on
 *          the marked cases.
 */
inline void test_map_rounds_like_the_device() {
  HS_EXPECT_EQ(map(2, 0, 3, 0, 10), 7);         // truncating map() gives 6
  HS_EXPECT_EQ(map(1, 0, 3, 0, 10), 3);         // 10/3 rounds down either way
  HS_EXPECT_EQ(map(2, 0, 10, 0, 3), 1);         // truncating map() gives 0
  HS_EXPECT_EQ(map(2, 0, 3, 10, 0), 3);         // descending output range
  HS_EXPECT_EQ(map(512, 0, 1023, 0, 255), 128); // truncating map() gives 127
  HS_EXPECT_EQ(map(0, 0, 1023, 0, 255), 0);     // endpoints stay exact
  HS_EXPECT_EQ(map(1023, 0, 1023, 0, 255), 255);
  HS_EXPECT_EQ(map(-1, 0, 10, 0, 100), -10); // extrapolation stays linear
  HS_EXPECT_EQ(map(11, 0, 10, 0, 100), 110);
  HS_EXPECT_EQ(map(-1, 0, 3, 10, 0), 14);
  HS_EXPECT_EQ(map(100000, 0, 1, 0, 100000), 1410065408);
}

/**
 * @brief Verifies addmod8 reduces the 8-bit-wrapped sum, as FastLED does.
 * @details FastLED subtracts m repeatedly from the uint8_t sum, so a sum past
 *          255 wraps before the reduction. Its m == 0 loop never terminates on
 *          the device; the host returns the wrapped sum.
 */
inline void test_addmod8_wraps_before_reducing() {
  HS_EXPECT_EQ(addmod8(10, 20, 16), 14); // no wrap: 30 % 16
  HS_EXPECT_EQ(addmod8(200, 100, 7), 2); // wraps to 44, then 44 % 7
  HS_EXPECT_EQ(addmod8(255, 1, 16), 0);  // wraps to 0
  HS_EXPECT_EQ(addmod8(250, 10, 0), 4);  // m == 0 -> wrapped sum
  for (int a = 0; a <= 255; ++a) {
    for (int b = 0; b <= 255; ++b) {
      uint8_t ref = static_cast<uint8_t>(a + b);
      while (ref >= 7)
        ref -= 7;
      HS_EXPECT_EQ(addmod8(static_cast<uint8_t>(a), static_cast<uint8_t>(b), 7),
                   ref);
    }
  }
}

/**
 * @brief Verifies random()/random8() do not divide by zero on a degenerate
 *        range and that a normal range stays in bounds.
 * @details Teensy returns zero for random(0) and the lower bound when the
 *          two-argument range is empty or inverted. A negative one-argument
 *          bound returning zero is a host-mock contract.
 */
inline void test_random_degenerate_range() {
  HS_EXPECT_EQ(random(0), 0);    // Arduino random(0) -> 0 (device-faithful)
  HS_EXPECT_EQ(random(-3), 0);   // negative bound -> 0 (host-mock contract)
  HS_EXPECT_EQ(random(5, 5), 5); // empty range -> min (device-faithful)
  HS_EXPECT_EQ(random(9, 4), 9); // inverted range -> min (device-faithful)
  HS_EXPECT_EQ(random8(0), 0);   // FastLED random8(0) -> 0
  // A normal range still falls inside [min, max).
  for (int i = 0; i < 64; ++i) {
    int v = random(3, 7);
    HS_EXPECT_GE(v, 3);
    HS_EXPECT_LE(v, 6);
  }
}

/** Pins empty-range draw consumption and unsigned wide-span arithmetic. */
inline void test_rand_int_contract() {
  const ScopedRng saved_rng(1337u);
  HS_EXPECT_EQ(hs::rand_int(5, 5), 5);
  HS_EXPECT_EQ(hs::rand_int(9, 4), 9);
  HS_EXPECT_EQ(hs::random()(), 0x4127FA43u);

  hs::random().seed(1337u);
  HS_EXPECT_EQ(hs::rand_int(INT_MIN, INT_MAX), static_cast<int>(0xC127FA43u));
}

/**
 * @brief Verifies beat16 promotes only sub-256 BPM to 8.8 fixed point.
 * @details FastLED treats 256 and above as an already-8.8 accum88, so a second
 *          shift there would truncate to 16 bits and alias onto an unrelated
 *          tempo. Pins both sides of the 256 boundary against beat88.
 */
inline void test_beat16_accum88_promotion() {
  hs::set_mock_time(250, 250000);
  HS_EXPECT_EQ(beat16(60), beat88(60 << 8));
  HS_EXPECT_EQ(beat16(60 << 8), beat16(60));
  HS_EXPECT_EQ(beat16(255), beat88(255 << 8));
  HS_EXPECT_EQ(beat16(256), beat88(256));
  HS_EXPECT_EQ(beat16(300), beat88(300));
  hs::clear_mock_time();
}

/**
 * @brief Verifies beatsin8 oscillates within [lowest, highest], is
 *        deterministic, applies phase_offset, and matches FastLED's LUT phase.
 */
inline void test_beatsin8_faithful() {
  // 60 BPM: 250 ms is the peak, 750 ms the trough.
  hs::set_mock_time(250, 250000);
  HS_EXPECT_EQ(beatsin8(60, 0, 255),
               255); // sin8(64)=255 -> scale8(255,255)=255
  uint8_t again = beatsin8(60, 0, 255);
  HS_EXPECT_EQ(again, 255); // deterministic under the same mock time

  hs::set_mock_time(750, 750000);
  HS_EXPECT_EQ(beatsin8(60, 0, 255), 1); // sin8(192)=1 -> scale8(1,255)=1

  // phase_offset (5th arg) shifts the wave: at t=0 the bare beat is the LUT
  // midpoint, a +64 offset advances it to the peak.
  hs::set_mock_time(0, 0);
  HS_EXPECT_EQ(beatsin8(60, 0, 255, 0, 0),
               128); // sin8(0)=128 -> scale8(128,255)=128
  HS_EXPECT_EQ(beatsin8(60, 0, 255, 0, 64),
               255); // sin8(64)=255 -> scale8(255,255)=255

  // Range fit holds across the whole cycle for a non-trivial [lowest, highest].
  for (unsigned long ms = 0; ms < 1000; ms += 37) {
    hs::set_mock_time(ms, ms * 1000);
    uint8_t v = beatsin8(120, 40, 90);
    HS_EXPECT_GE(v, 40);
    HS_EXPECT_LE(v, 90);
  }
  hs::clear_mock_time();
}

/**
 * @brief Verifies beatsin16 is value-exact at known phases and stays in range
 *        across a full cycle.
 * @details beatsin16 = lowest + scale16(sin16(beat16(...)) + 32768,
 *          highest-lowest).
 */
inline void test_beatsin16_golden() {
  hs::set_mock_time(0, 0);
  // phase 0:      sin16(0)=0      -> +32768 -> scale16(32768,4000)=2000 -> 3000
  HS_EXPECT_EQ(beatsin16(90, 1000, 5000, 0, 0), 3000);
  // phase 16384:  sin16=32645     -> 65413  -> scale16(65413,4000)=3993 -> 4993
  HS_EXPECT_EQ(beatsin16(90, 1000, 5000, 0, 16384), 4993);
  // phase 49152:  sin16=-32645    -> 123    -> scale16(123,4000)=7      -> 1007
  HS_EXPECT_EQ(beatsin16(90, 1000, 5000, 0, 49152), 1007);

  for (unsigned long ms = 0; ms < 1000; ms += 53) {
    hs::set_mock_time(ms, ms * 1000);
    uint16_t v = beatsin16(90, 1000, 5000);
    HS_EXPECT_GE(v, 1000);
    HS_EXPECT_LE(v, 5000);
  }
  hs::clear_mock_time();
}

/**
 * @brief Verifies Serial.printf and comparison-operand output.
 */
inline void test_stdout_formatting() {
  const auto text = capture_stdout([] {
    Serial.printf("req %u / cap %u", 12u, 48u);
    std::putchar('|');
    print_operand(nullptr);
    std::putchar('|');
    print_operand(static_cast<const char *>(nullptr));
    std::putchar('|');
    print_operand(std::string_view{});
    std::putchar('|');
    print_operand(std::string_view("a\0b", 3));
    std::putchar('|');
    print_operand("text");
  });
  HS_EXPECT_TRUE(text.has_value());
  if (!text)
    return;
  constexpr char EXPECTED[] =
      "req 12 / cap 48|null|null|\"\"|\"a\0b\"|\"text\"";
  HS_EXPECT_EQ(std::string_view(*text),
               std::string_view(EXPECTED, sizeof(EXPECTED) - 1));
}

/**
 * @brief Checks harness failure counts, including after the print cap.
 * @details Covers empty modules, context push/pop and output, approved skips,
 * size-check early return, and NaN, infinity and null expectations.
 */
inline void test_harness_counts_failures() {
  const Stats saved = stats();
  const FailPrintBudget saved_budget = fail_print_budget();
  constexpr int EXTRA = 5;
  int failed_delta = -1;
  int passed_delta = -1;
  int suppressed = -1;
  int empty_module = -1;
  int skipped_delta = -1;
  bool size_returned = false;
  const auto text = capture_stdout([&] {
    const Stats before = stats();
    fail_print_budget() = FailPrintBudget{};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    HS_EXPECT_TRUE(false);
    HS_EXPECT_EQ(1, 2);
    HS_EXPECT_NEAR(nan, nan, 1.0);
    HS_EXPECT_NEAR(inf, inf, 1.0);
    HS_EXPECT_STREQ(nullptr, "");
    HS_EXPECT_NEAR_REL(1.0, 2.0, 0.01);
    HS_EXPECT_NEAR_REL(2.0, 2.0, 0.01);
    const std::array<int, 1> VALUES{1};
    HS_EXPECT_SIZE_OR_RETURN(VALUES, 1);
    const auto wrong_size = [&] {
      HS_EXPECT_SIZE_OR_RETURN(VALUES, 2);
      size_returned = true;
    };
    wrong_size();
    const int depth = context_depth();
    const auto nest = [&](auto &&self, int remaining) -> void {
      if (remaining == 0) {
        HS_EXPECT_EQ(context_depth(), depth + CONTEXT_CAP + 2);
        print_context();
        return;
      }
      ContextScope scope("nested", remaining);
      self(self, remaining - 1);
    };
    nest(nest, CONTEXT_CAP + 2);
    {
      ContextScope pair("pair", 3, 4);
      print_context();
    }
    HS_EXPECT_EQ(context_depth(), depth);
    skip_case(FAST_MATH_APPROVED_SKIPS[0], "harness self-test");
#if defined(HS_TEST_FAST_MATH)
    skip_case("unapproved_harness_skip", "harness self-test");
#endif
    skipped_delta = stats().skipped - before.skipped;
    for (int i = 0; i < FAIL_PRINT_CAP + EXTRA; ++i)
      HS_EXPECT_TRUE(false);
    failed_delta = stats().failed - before.failed;
    passed_delta = stats().passed - before.passed;
    suppressed = fail_print_budget().suppressed;
    empty_module = end_module(begin_module("harness_empty"));
  });
  stats() = saved;
  fail_print_budget() = saved_budget;

  HS_EXPECT_TRUE(text.has_value());
  constexpr int UNAPPROVED_SKIP =
#if defined(HS_TEST_FAST_MATH)
      1;
#else
      0;
#endif
  HS_EXPECT_EQ(failed_delta, 7 + FAIL_PRINT_CAP + EXTRA + UNAPPROVED_SKIP);
  HS_EXPECT_EQ(passed_delta, 4);
  HS_EXPECT_EQ(suppressed, 7 + EXTRA);
  HS_EXPECT_EQ(empty_module, 1);
  HS_EXPECT_EQ(skipped_delta, 1 + UNAPPROVED_SKIP);
  HS_EXPECT_FALSE(size_returned);
  if (text) {
    HS_EXPECT_NE(text->find("rel_error="), std::string::npos);
    HS_EXPECT_NE(text->find("pair=(3, 4)}"), std::string::npos);
    HS_EXPECT_NE(text->find(" | nested=10 "), std::string::npos);
    HS_EXPECT_EQ(text->find("nested=1 "), std::string::npos);
    HS_EXPECT_EQ(text->find("nested=1}"), std::string::npos);
  }
  HS_EXPECT_FALSE(approx(std::nanf(""), std::nanf(""), 1.0f));
  HS_EXPECT_FALSE(approx(std::numeric_limits<float>::infinity(),
                         std::numeric_limits<float>::infinity(), 1.0f));
  HS_EXPECT_FALSE(str_equal(nullptr, ""));
  HS_EXPECT_TRUE(str_equal(nullptr, nullptr));
}

/** @brief Verifies debug telemetry starts off and is foreground-configurable. */
inline void test_debug_telemetry_configuration() {
  static_assert(!hs::DEBUG_TELEMETRY_DEFAULT);
  hs::configure_debug_telemetry();
  HS_EXPECT_FALSE(hs::debug);

  hs::configure_debug_telemetry(true);
  HS_EXPECT_TRUE(hs::debug);
  hs::configure_debug_telemetry(false);
  HS_EXPECT_FALSE(hs::debug);
}

/**
 * @brief Verifies rand_f() stays in the half-open interval [0, 1) and that
 *        random_to_unit() clamps only the top band.
 * @details The top band of RNG draws rounds value/max to exactly 1.0f, which
 *          would make (int)(rand_f()*N) index N out of bounds; random_to_unit()
 *          clamps those to the float just below 1.0f and leaves the rest
 *          unchanged.
 */
inline void test_rand_f_half_open() {
  constexpr uint32_t MAX = 0xFFFFFFFFu; // hs::Pcg32::max()
  // The boundary case: the naive ratio is 1.0f, the clamp pulls it to the float
  // just below.
  HS_EXPECT_EQ(hs::random_to_unit(MAX), 0x1.fffffep-1f);
  HS_EXPECT_LT(hs::random_to_unit(MAX - 64), 1.0f); // rest of the top band
  // Ordinary draws pass through unchanged.
  HS_EXPECT_EQ(hs::random_to_unit(0), 0.0f);
  HS_EXPECT_NEAR(hs::random_to_unit(MAX / 2), 0.5f, 1e-6f);
  // And the live generator never escapes [0, 1) across a long sweep.
  for (int i = 0; i < 100000; ++i) {
    float r = hs::rand_f();
    HS_EXPECT_GE(r, 0.0f);
    HS_EXPECT_LT(r, 1.0f);
  }
}

/** @brief Extreme finite ranges stay bounded and consume one draw per call. */
inline void test_rand_f_extreme_range() {
  constexpr float LIMIT = std::numeric_limits<float>::max();
  hs::Pcg32 expected = hs::random();
  for (float lower : {-LIMIT, -LIMIT / 2.0f}) {
    for (int i = 0; i < 256; ++i) {
      const float value = hs::rand_f(lower, LIMIT);
      HS_EXPECT_TRUE(std::isfinite(value));
      HS_EXPECT_GE(value, lower);
      HS_EXPECT_TRUE(value <= LIMIT);
      expected();
    }
  }
  HS_EXPECT_EQ(hs::random()(), expected());
}

static_assert(hs::epoch_seed(1) == 0xb6a8a9b313caa00bULL);
static_assert(hs::epoch_seed(2) == 0xcb7f284b67d605c9ULL);

/**
 * @brief Verifies hs::epoch_seed: epoch 0 is the exact identity seed (the
 *        stream is byte-identical to a default Pcg32), and distinct epochs
 *        yield distinct seeds and draw streams.
 * @details Only local Pcg32 instances are used, so the shared hs::random()
 *          stream is untouched.
 */
inline void test_epoch_seed() {
  HS_EXPECT_EQ(hs::epoch_seed(0), 1337u);
  hs::Pcg32 def;
  hs::Pcg32 zero(hs::epoch_seed(0));
  for (int i = 0; i < 64; ++i)
    HS_EXPECT_EQ(zero(), def());

  // Distinct epochs diverge within the first few draws.
  hs::Pcg32 a(hs::epoch_seed(1));
  hs::Pcg32 b(hs::epoch_seed(2));
  bool diverged = false;
  for (int i = 0; i < 4 && !diverged; ++i)
    diverged = a() != b();
  HS_EXPECT_TRUE(diverged);

  // No seed or first-draw collision across epochs 0..1000.
  std::vector<uint64_t> seeds;
  std::vector<uint32_t> draws;
  seeds.reserve(1001);
  draws.reserve(1001);
  for (uint32_t e = 0; e <= 1000; ++e) {
    seeds.push_back(hs::epoch_seed(e));
    hs::Pcg32 g(seeds.back());
    draws.push_back(g());
  }
  std::sort(seeds.begin(), seeds.end());
  HS_EXPECT_TRUE(std::adjacent_find(seeds.begin(), seeds.end()) == seeds.end());
  std::sort(draws.begin(), draws.end());
  HS_EXPECT_TRUE(std::adjacent_find(draws.begin(), draws.end()) == draws.end());
}

/**
 * @brief Pins stable effect seeds to case-sensitive effect identifiers.
 * @details The literals use the project FNV-1a fold seeded with
 *          `hs_test::HASH_SEED64`, xor 1337, through the splitmix64 finalizer.
 */
inline void test_stable_effect_seed() {
  constexpr uint64_t KALEIDOSCOPE_MELT_SEED = 0x1f4df039f490227bULL;
  constexpr uint64_t EMPTY_ID_SEED = 0x2e47f4ef9cdf08afULL;
  HS_EXPECT_EQ(hs::stable_effect_seed("kaleidoscope-melt"),
               KALEIDOSCOPE_MELT_SEED);
  HS_EXPECT_EQ(hs::stable_effect_seed(""), EMPTY_ID_SEED);
  static_assert(hs::stable_effect_seed("kaleidoscope-melt") !=
                hs::stable_effect_seed("kaleidoscope-smooth"));
  HS_EXPECT_TRUE(KALEIDOSCOPE_MELT_SEED !=
                 hs::stable_effect_seed("KaleidoscopeMelt"));
}

/**
 * @brief Pins Pcg32's draw stream to golden values taken from the published PCG
 *        XSH-RR 64/32 reference.
 * @details Computed from M. E. O'Neill's published pcg32_srandom_r /
 *          pcg32_random_r with seq = Pcg32::STREAM_SEQ.
 */
inline void test_pcg32_golden_stream() {
  // Seed 1337: the default, and what hs::random() and epoch 0 both use.
  static constexpr uint32_t GOLDEN_1337[] = {
      0x4127FA43u, 0xCF153AABu, 0xB659E509u, 0x38CB22FCu,
      0xB8D410F2u, 0xA18FC7C6u, 0xF01CC07Bu, 0x3BF984CCu};
  hs::Pcg32 gen;
  for (uint32_t expected : GOLDEN_1337)
    HS_EXPECT_EQ(gen(), expected);

  // A second seed pins the `state += s` that sits between the two warmup draws:
  // a seeding path that dropped it would replay GOLDEN_1337 here.
  static constexpr uint32_t GOLDEN_12345[] = {0x4EC4235Cu, 0x010BA2A3u,
                                              0xC79989B1u, 0xAAAB1544u};
  hs::Pcg32 other(12345u);
  for (uint32_t expected : GOLDEN_12345)
    HS_EXPECT_EQ(other(), expected);
}

/**
 * @brief Pins hs::shuffle's exact permutation and its draw count for a fixed
 *        seed and array.
 * @details Descending Fisher-Yates, one draw per step. Derived by hand over
 *          the GOLDEN_1337 Pcg32 draws: j = draw % (i + 1) for i = 7 down to 1
 *          yields j = 3, 1, 5, 0, 2, 2, 1.
 */
inline void test_shuffle_golden_permutation() {
  const ScopedRng saved_rng(1337u);
  int values[8] = {0, 1, 2, 3, 4, 5, 6, 7};
  hs::shuffle(values, values + 8);
  static constexpr int GOLDEN[8] = {4, 6, 7, 2, 0, 5, 1, 3};
  for (int i = 0; i < 8; ++i)
    HS_EXPECT_EQ(values[i], GOLDEN[i]);

  // Exactly n-1 draws consumed, so the next one is the seeded stream's 8th.
  HS_EXPECT_EQ(hs::random()(), 0x3BF984CCu);
}

/**
 * @brief Verifies CRGB's single-argument constructor decodes a 0xRRGGBB
 *        colorcode like FastLED rather than as a grayscale fill.
 */
inline void test_crgb_colorcode_constructor() {
  CRGB orange(0xFF8000u);
  HS_EXPECT_EQ(orange.r, 0xFF);
  HS_EXPECT_EQ(orange.g, 0x80);
  HS_EXPECT_EQ(orange.b, 0x00);
  CRGB teal(0x008080u);
  HS_EXPECT_EQ(teal.r, 0x00);
  HS_EXPECT_EQ(teal.g, 0x80);
  HS_EXPECT_EQ(teal.b, 0x80);
}

/**
 * @brief Verifies the EVERY_N_SECONDS throttle quantizes to whole seconds like
 *        FastLED's CEveryNSeconds, while EVERY_N_MILLIS stays exact.
 * @details FastLED stamps and compares `millis() / 1000`, so a throttle
 *          constructed part-way through a second first fires that fraction
 *          short of a full period.
 */
inline void test_every_n_seconds_quantizes() {
  hs::set_mock_time(9500, 9500000);
  hs::EveryNSeconds every_ten_s(10);
  hs::EveryNMillis every_ten_thousand_ms(10000);

  hs::set_mock_time(18999, 18999000);
  HS_EXPECT_FALSE(every_ten_s.ready());

  // Second 19 minus the construction stamp of second 9 is a full period, 9.5 s
  // of wall clock after construction.
  hs::set_mock_time(19000, 19000000);
  HS_EXPECT_TRUE(every_ten_s.ready());
  HS_EXPECT_FALSE(every_ten_thousand_ms.ready());

  hs::set_mock_time(19500, 19500000);
  HS_EXPECT_TRUE(every_ten_thousand_ms.ready());

  // Re-stamped at second 19, so the next fire is second 29.
  hs::set_mock_time(28999, 28999000);
  HS_EXPECT_FALSE(every_ten_s.ready());
  hs::set_mock_time(29000, 29000000);
  HS_EXPECT_TRUE(every_ten_s.ready());

  hs::clear_mock_time();
}

/** @brief Millisecond throttles fire on the exact elapsed tick across wrap. */
inline void test_every_n_millis_wrap() {
  hs::set_mock_time(0xFFFFFF00u, 0);
  hs::EveryNMillis throttle(1000);
  hs::set_mock_time(0xFFFFFFF0u, 0);
  HS_EXPECT_FALSE(throttle.ready());
  hs::set_mock_time(743, 0);
  HS_EXPECT_FALSE(throttle.ready());
  hs::set_mock_time(744, 0);
  HS_EXPECT_TRUE(throttle.ready());
  hs::clear_mock_time();
}

/**
 * @brief Runs every platform-mock test under the "platform" module scope.
 * @return The module's failure count.
 */
inline int run_platform_tests() {
  hs_test::ModuleFixture fixture("platform");

  HS_RUN(test_sin8_golden);
  HS_RUN(test_sin16_golden);
  HS_RUN(test_scale_golden);
  HS_RUN(test_map8_fastled_semantics);
  HS_RUN(test_map_degenerate_range);
  HS_RUN(test_map_rounds_like_the_device);
  HS_RUN(test_addmod8_wraps_before_reducing);
  HS_RUN(test_random_degenerate_range);
  HS_RUN(test_rand_int_contract);
  HS_RUN(test_rand_f_half_open);
  HS_RUN(test_rand_f_extreme_range);
  HS_RUN(test_epoch_seed);
  HS_RUN(test_stable_effect_seed);
  HS_RUN(test_pcg32_golden_stream);
  HS_RUN(test_shuffle_golden_permutation);
  HS_RUN(test_crgb_colorcode_constructor);
  HS_RUN(test_beat16_accum88_promotion);
  HS_RUN(test_beatsin8_faithful);
  HS_RUN(test_beatsin16_golden);
  HS_RUN(test_stdout_formatting);
  HS_RUN(test_harness_counts_failures);
  HS_RUN(test_debug_telemetry_configuration);
  HS_RUN(test_every_n_seconds_quantizes);
  HS_RUN(test_every_n_millis_wrap);

  return fixture.result();
}

} // namespace platform_tests
} // namespace hs_test
