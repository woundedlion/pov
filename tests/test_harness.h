/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Shared test harness: global Stats counter, HS_EXPECT_* macros, and
 * per-module scopes that report deltas from that counter.
 */
#pragma once

#include "core/platform/hash_constants.h"

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <string_view>
#include <type_traits>
#include <utility>

namespace hs_test {

/** @brief Advances a deterministic xorshift32 sequence.
 * @param state Nonzero generator state, updated in place.
 * @return Next generator value. */
inline uint32_t xorshift32(uint32_t &state) {
  state ^= state << 13;
  state ^= state >> 17;
  state ^= state << 5;
  return state;
}

/** @brief Advances a deterministic xorshift64 sequence.
 * @param state Nonzero generator state, updated in place.
 * @return Next generator value. */
inline uint64_t xorshift64(uint64_t &state) {
  state ^= state << 13;
  state ^= state >> 7;
  state ^= state << 17;
  return state;
}

/** @brief Reads a process environment variable.
 * @param name NUL-terminated variable name.
 * @return Borrowed value, or null when unset. */
inline const char *env_var(const char *name) {
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#endif
  return std::getenv(name);
#if defined(__clang__)
#pragma clang diagnostic pop
#endif
}

/** @brief Opens a file.
 * @param path NUL-terminated file path.
 * @param mode NUL-terminated `std::fopen` mode.
 * @return Open stream owned by the caller, or null on failure. */
inline std::FILE *open_file(const char *path, const char *mode) {
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#endif
  return std::fopen(path, mode);
#if defined(__clang__)
#pragma clang diagnostic pop
#endif
}

/** @brief Reads a binary test setting, exiting on an invalid value.
 * @param name Environment variable name.
 * @return True for 1, false for 0, empty or unset. */
inline bool binary_flag(const char *name) {
  const char *value = env_var(name);
  if (!value || !*value || std::string_view(value) == "0")
    return false;
  if (std::string_view(value) == "1")
    return true;
  std::fprintf(stderr, "run_tests: %s must be 0 or 1\n", name);
  std::exit(2);
}

/** @brief Reports whether a skipped case must fail the run. */
inline bool skips_are_errors() { return binary_flag("HS_SKIPS_ARE_ERRORS"); }

/** Project seed for the FNV-1a 64-bit fold. */
inline constexpr uint64_t HASH_SEED64 = hs::FNV1A_64_PROJECT_SEED;

/**
 * @brief Folds one byte into a running FNV-1a 64-bit hash.
 * @param hash Running hash, seeded from HASH_SEED64.
 * @param byte Byte to absorb.
 * @return The updated hash.
 */
inline constexpr uint64_t fnv1a64_byte(uint64_t hash, uint8_t byte) {
  return (hash ^ byte) * hs::FNV1A_64_PRIME;
}

/**
 * @brief Folds a 16-bit channel, low byte first.
 * @param hash Running hash.
 * @param channel Channel to absorb.
 * @return The updated hash.
 */
inline constexpr uint64_t fnv1a64_channel(uint64_t hash, uint16_t channel) {
  return fnv1a64_byte(fnv1a64_byte(hash, static_cast<uint8_t>(channel)),
                      static_cast<uint8_t>(channel >> 8));
}

/**
 * @brief Folds a byte span into a running FNV-1a 64-bit hash.
 * @param data Span start.
 * @param n Byte count.
 * @param hash Seed, letting a key be built from several spans.
 * @return The updated hash.
 */
inline uint64_t fnv1a64_bytes(const void *data, size_t n,
                              uint64_t hash = HASH_SEED64) {
  const uint8_t *p = static_cast<const uint8_t *>(data);
  for (size_t i = 0; i < n; ++i)
    hash = fnv1a64_byte(hash, p[i]);
  return hash;
}

/**
 * @brief Process-wide pass/fail tally shared by every test suite.
 * @details Single-threaded: the counters are plain ints, so every HS_EXPECT_*
 * must run on the main thread. A helper thread hands its observation back
 * through a std::atomic and the main thread asserts after join().
 */
struct Stats {
  int passed = 0; /**< Count of comparisons that succeeded. */
  int failed = 0; /**< Count of comparisons that failed. */
  int skipped =
      0; /**< Count of suites/cases skipped (never counted as passed). */
};

/**
 * @brief Accessor for the single process-wide pass/fail counter.
 * @return Reference to the function-local static Stats shared by all suites.
 */
inline Stats &stats() {
  static Stats s;
  return s;
}

/** @brief FAIL lines printed per module before further failures print nothing. */
inline constexpr int FAIL_PRINT_CAP = 50;

/**
 * @brief Per-module FAIL-line print budget.
 * @details Only printing is capped; Stats::failed still counts every failure.
 */
struct FailPrintBudget {
  int printed = 0;    /**< FAIL lines printed since the current begin_module. */
  int suppressed = 0; /**< Failures whose line was withheld by the cap. */
};

/** @brief Accessor for the process-wide FAIL-line print budget. */
inline FailPrintBudget &fail_print_budget() {
  static FailPrintBudget b;
  return b;
}

/**
 * @brief Claims one FAIL line from the current module's print budget.
 * @return True if the caller should print; false after the cap, having tallied
 * the failure as suppressed.
 */
inline bool claim_fail_print() {
  FailPrintBudget &b = fail_print_budget();
  if (b.printed >= FAIL_PRINT_CAP) {
    ++b.suppressed;
    return false;
  }
  ++b.printed;
  return true;
}

/**
 * @brief Tests whether two floats are finite and close enough to be equal.
 * @param a First value.
 * @param b Second value.
 * @param tol Maximum allowed absolute difference, in the same units as a and b.
 * @return True iff both values are finite and within tol of each other.
 */
inline bool approx(float a, float b, float tol) {
  return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= tol;
}

/** @brief Accumulates the largest error without discarding NaN samples. */
template <typename T> inline T fold_worst(T worst, T error) {
  return std::isnan(error) || error > worst ? error : worst;
}

/**
 * @brief Tests whether two doubles are finite and close enough to be equal.
 * @param a First value.
 * @param b Second value.
 * @param tol Maximum allowed absolute difference, in the same units as a and b.
 * @return True iff both values are finite and within tol of each other.
 * @details HS_EXPECT_NEAR captures operands as double; comparing in float
 * would mask sub-float-epsilon differences.
 */
inline bool approx(double a, double b, double tol) {
  return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= tol;
}

/**
 * @brief Tests finite doubles with a tolerance relative to their magnitude.
 */
inline bool approx_rel(double a, double b, double rel_tol) {
  return std::isfinite(a) && std::isfinite(b) &&
         std::abs(a - b) <= rel_tol * std::max(std::abs(a), std::abs(b));
}

namespace detail {
/**
 * @brief Structural detection for the engine's small value types, so
 * print_operand shows components without depending on the engine headers.
 */
template <class T, class = void> struct has_rgb : std::false_type {};
template <class T>
struct has_rgb<T, std::void_t<decltype(std::declval<const T &>().r),
                              decltype(std::declval<const T &>().g),
                              decltype(std::declval<const T &>().b)>>
    : std::true_type {};

template <class T, class = void> struct has_xyz : std::false_type {};
template <class T>
struct has_xyz<T, std::void_t<decltype(std::declval<const T &>().x),
                              decltype(std::declval<const T &>().y),
                              decltype(std::declval<const T &>().z)>>
    : std::true_type {};

template <class T, class = void> struct has_r_v : std::false_type {};
template <class T>
struct has_r_v<T, std::void_t<decltype(std::declval<const T &>().r),
                              decltype(std::declval<const T &>().v)>>
    : std::true_type {};

template <class T, class = void> struct has_re_im : std::false_type {};
template <class T>
struct has_re_im<T, std::void_t<decltype(std::declval<const T &>().re),
                                decltype(std::declval<const T &>().im)>>
    : std::true_type {};

template <class T, class = void> struct has_color_alpha : std::false_type {};
template <class T>
struct has_color_alpha<T,
                       std::void_t<decltype(std::declval<const T &>().color),
                                   decltype(std::declval<const T &>().alpha)>>
    : std::true_type {};
} // namespace detail

/**
 * @brief One frame of the scoped assertion-context stack.
 * @details Formatting happens only when a failure prints.
 */
struct ContextFrame {
  const char *label = nullptr; /**< Caller-owned; must outlive the scope. */
  long long a = 0; /**< First coordinate, printed when arity >= 1. */
  long long b = 0; /**< Second coordinate, printed when arity == 2. */
  int arity = 0;   /**< Number of coordinates carried, 0..2. */
};

/** @brief Context frames retained; deeper pushes are counted, not stored. */
inline constexpr int CONTEXT_CAP = 8;

/** @brief Accessor for the process-wide context frame array. */
inline ContextFrame *context_frames() {
  static ContextFrame frames[CONTEXT_CAP];
  return frames;
}

/** @brief Accessor for the live context depth (may exceed CONTEXT_CAP). */
inline int &context_depth() {
  static int d = 0;
  return d;
}

/** @brief Prints the live context frames as " {outer | inner=(x, y)}". */
inline void print_context() {
  const int n = std::min(context_depth(), CONTEXT_CAP);
  for (int i = 0; i < n; ++i) {
    const ContextFrame &f = context_frames()[i];
    std::printf("%s%s", i == 0 ? "  {" : " | ", f.label ? f.label : "?");
    if (f.arity == 1)
      std::printf("=%lld", f.a);
    else if (f.arity == 2)
      std::printf("=(%lld, %lld)", f.a, f.b);
  }
  if (n > 0)
    std::printf("}");
}

/**
 * @brief RAII label naming what the enclosing block is asserting about.
 * @details Each failure prints the outermost `CONTEXT_CAP` live scopes.
 */
class ContextScope {
public:
  explicit ContextScope(const char *label) { push(label, 0, 0, 0); }
  ContextScope(const char *label, long long a) { push(label, a, 0, 1); }
  ContextScope(const char *label, long long a, long long b) {
    push(label, a, b, 2);
  }
  template <std::floating_point T> ContextScope(const char *, T) = delete;
  template <typename A, typename B>
    requires(std::floating_point<A> || std::floating_point<B>)
  ContextScope(const char *, A, B) = delete;
  ~ContextScope() { --context_depth(); }
  ContextScope(const ContextScope &) = delete;
  ContextScope &operator=(const ContextScope &) = delete;

private:
  static void push(const char *label, long long a, long long b, int arity) {
    const int d = context_depth()++;
    if (d < CONTEXT_CAP)
      context_frames()[d] = ContextFrame{label, a, b, arity};
  }
};

/**
 * @brief Prints a single comparison operand in a type-appropriate format.
 * @tparam T Operand type.
 * @param v The operand value to print.
 * @details Formats strings, arithmetic values, enums, pointers and nullptr.
 * Recursively prints r/g/b, x/y/z, r/v, re/im or color/alpha fields for
 * matching value types. Other operands print "?".
 */
template <class T> inline void print_operand(const T &v) {
  if constexpr (std::is_null_pointer_v<T>) {
    std::printf("null");
  } else if constexpr (std::is_convertible_v<const T &, std::string_view>) {
    if constexpr (std::is_pointer_v<T>) {
      if (v == nullptr) {
        std::printf("null");
        return;
      }
    }
    const std::string_view text(v);
    std::putchar('"');
    if (!text.empty())
      std::fwrite(text.data(), 1, text.size(), stdout);
    std::putchar('"');
  } else if constexpr (std::is_same_v<T, bool>) {
    std::printf("%s", v ? "true" : "false");
  } else if constexpr (std::is_floating_point_v<T>) {
    std::printf("%.*Lg", std::numeric_limits<T>::max_digits10,
                static_cast<long double>(v));
  } else if constexpr (std::is_enum_v<T>) {
    std::printf("%lld", static_cast<long long>(
                            static_cast<std::underlying_type_t<T>>(v)));
  } else if constexpr (std::is_integral_v<T>) {
    if constexpr (std::is_signed_v<T>)
      std::printf("%lld", static_cast<long long>(v));
    else
      std::printf("%llu", static_cast<unsigned long long>(v));
  } else if constexpr (std::is_pointer_v<T>) {
    std::printf("%p", static_cast<const void *>(v));
  } else if constexpr (detail::has_rgb<T>::value) {
    std::printf("(r=");
    print_operand(v.r);
    std::printf(" g=");
    print_operand(v.g);
    std::printf(" b=");
    print_operand(v.b);
    std::printf(")");
  } else if constexpr (detail::has_xyz<T>::value) {
    std::printf("(x=");
    print_operand(v.x);
    std::printf(" y=");
    print_operand(v.y);
    std::printf(" z=");
    print_operand(v.z);
    std::printf(")");
  } else if constexpr (detail::has_r_v<T>::value) {
    std::printf("(r=");
    print_operand(v.r);
    std::printf(" v=");
    print_operand(v.v);
    std::printf(")");
  } else if constexpr (detail::has_re_im<T>::value) {
    std::printf("(re=");
    print_operand(v.re);
    std::printf(" im=");
    print_operand(v.im);
    std::printf(")");
  } else if constexpr (detail::has_color_alpha<T>::value) {
    std::printf("(color=");
    print_operand(v.color);
    std::printf(" alpha=");
    print_operand(v.alpha);
    std::printf(")");
  } else {
    std::printf("?");
  }
}

/**
 * @brief Records the result of a comparison and, on failure, prints operands.
 * @tparam A Type of the first operand.
 * @tparam B Type of the second operand.
 * @param ok Whether the comparison succeeded.
 * @param a First operand, printed on failure.
 * @param b Second operand, printed on failure.
 * @param expr Stringified comparison expression for the failure message.
 * @param case_name Test function containing the assertion.
 * @param file Source file name of the call site.
 * @param line Source line number of the call site.
 */
template <class A, class B>
inline void report_cmp(bool ok, const A &a, const B &b, const char *expr,
                       const char *case_name, const char *file, int line) {
  if (ok) {
    ++stats().passed;
    return;
  }
  ++stats().failed;
  if (!claim_fail_print())
    return;
  std::printf("  FAIL [%s] %s:%d  %s  (", case_name, file, line, expr);
  print_operand(a);
  std::printf(" vs ");
  print_operand(b);
  std::printf(")");
  print_context();
  std::printf("\n");
}

/**
 * @brief Compares two C strings by content.
 * @param a First string; may be null.
 * @param b Second string; may be null.
 * @return True iff both are null, or both are non-null and spell the same text.
 * @details A null operand is distinct from every string, the empty one
 * included, so a missing name never reads as a match.
 */
inline bool str_equal(const char *a, const char *b) {
  if (a == nullptr || b == nullptr)
    return a == b;
  return std::string_view(a) == std::string_view(b);
}

namespace detail {
/** @brief Detects a decayed char / const char pointer operand. */
template <class T>
inline constexpr bool IS_C_STRING =
    std::is_pointer_v<std::decay_t<T>> &&
    std::is_same_v<std::remove_cv_t<std::remove_pointer_t<std::decay_t<T>>>,
                   char>;
} // namespace detail

/**
 * @brief Relative slack HS_EXPECT_NEAR, HS_EXPECT_NEAR_REL and floating-point
 *        HS_EXPECT_EQ get in the fast-math leg.
 * @details That leg exists to catch breakage under the shipping float mode:
 * NaN or Inf escaping, wrong branches, blank output. Reassociation legally
 * moves results by rounding amounts that depend on inlining, so those
 * tolerances widen to this fraction of the operands' magnitude. The vector,
 * quaternion and complex checks, and the IEEE legs, hold every tolerance as
 * written.
 */
#if defined(HS_TEST_FAST_MATH)
inline constexpr double FAST_MATH_REL_SLACK = 1e-3;
#else
inline constexpr double FAST_MATH_REL_SLACK = 0.0;
#endif

/** @brief Quantized output codes the fast-math leg lets two paths differ by. */
#if defined(HS_TEST_FAST_MATH)
inline constexpr int FAST_MATH_CODE_SLACK = 1;
#else
inline constexpr int FAST_MATH_CODE_SLACK = 0;
#endif

namespace detail {
/** @brief Detects a quantized colour: same-typed integral r, g and b. */
template <typename T>
concept RGB_CODES = requires(const T &t) {
  requires std::is_integral_v<decltype(t.r)>;
  requires std::is_same_v<decltype(t.r), decltype(t.g)>;
  requires std::is_same_v<decltype(t.r), decltype(t.b)>;
};

/** @brief Distance between two channel codes. */
template <typename T> inline long long code_gap(T a, T b) {
  return a > b ? static_cast<long long>(a - b) : static_cast<long long>(b - a);
}
} // namespace detail

/**
 * @brief HS_EXPECT_EQ's comparison: exact, except that in the fast-math leg two
 *        floating-point operands may differ by FAST_MATH_REL_SLACK of their
 *        magnitude and two colours by FAST_MATH_CODE_SLACK codes per channel.
 * @param a Left operand.
 * @param b Right operand.
 * @return Whether the operands count as equal.
 */
template <typename A, typename B>
inline bool values_equal(const A &a, const B &b) {
  if constexpr (std::is_floating_point_v<A> && std::is_floating_point_v<B> &&
                FAST_MATH_REL_SLACK > 0.0)
    return a == b || approx_rel(static_cast<double>(a), static_cast<double>(b),
                                FAST_MATH_REL_SLACK);
  else if constexpr (std::is_same_v<A, B> && detail::RGB_CODES<A> &&
                     FAST_MATH_CODE_SLACK > 0)
    return detail::code_gap(a.r, b.r) <= FAST_MATH_CODE_SLACK &&
           detail::code_gap(a.g, b.g) <= FAST_MATH_CODE_SLACK &&
           detail::code_gap(a.b, b.b) <= FAST_MATH_CODE_SLACK;
  else
    return a == b;
}

/**
 * @brief Records a near-equality result and, on failure, prints operands and
 * delta.
 * @param a First value.
 * @param b Second value.
 * @param tol Maximum allowed absolute difference, in the same units as a and b.
 * @param expr Stringified comparison expression for the failure message.
 * @param case_name Test function containing the assertion.
 * @param file Source file name of the call site.
 * @param line Source line number of the call site.
 */
inline void report_near(double a, double b, double tol, const char *expr,
                        const char *case_name, const char *file, int line) {
  if (approx(a, b,
             std::max(tol, FAST_MATH_REL_SLACK *
                               std::max(std::fabs(a), std::fabs(b))))) {
    ++stats().passed;
    return;
  }
  ++stats().failed;
  if (!claim_fail_print())
    return;
  std::printf("  FAIL [%s] %s:%d  %s  (%.17g vs %.17g, delta=%g)", case_name,
              file, line, expr, a, b, std::fabs(a - b));
  print_context();
  std::printf("\n");
}

/**
 * @brief Records a relative near-equality result and prints its relative error.
 */
inline void report_near_rel(double a, double b, double rel_tol,
                            const char *expr, const char *case_name,
                            const char *file, int line) {
  if (approx_rel(a, b, std::max(rel_tol, FAST_MATH_REL_SLACK))) {
    ++stats().passed;
    return;
  }
  ++stats().failed;
  if (!claim_fail_print())
    return;
  const double scale = std::max(std::fabs(a), std::fabs(b));
  const double rel_error =
      scale > 0.0 ? std::fabs(a - b) / scale : std::fabs(a - b);
  std::printf("  FAIL [%s] %s:%d  %s  (%.17g vs %.17g, rel_error=%g)",
              case_name, file, line, expr, a, b, rel_error);
  print_context();
  std::printf("\n");
}

/** Approved skipped cases under fast-math. */
inline constexpr const char *FAST_MATH_APPROVED_SKIPS[]{
    "test_blend_outputs_denormal_alpha"};

/**
 * @brief Records one skipped sub-case and names what retired it.
 * @param case_name Test function that skipped, normally __func__.
 * @param reason Phrase naming the configuration that retired the case.
 * @details run_tests fails on skips when HS_SKIPS_ARE_ERRORS=1.
 * Fast-math builds also count an unapproved skip name as a failure here.
 */
inline void skip_case(const char *case_name, const char *reason) {
  ++stats().skipped;
  std::printf("  SKIP [%s] %s\n", case_name, reason);
#if defined(HS_TEST_FAST_MATH)
  const std::string_view case_value(case_name);
  if (std::none_of(
          std::begin(FAST_MATH_APPROVED_SKIPS),
          std::end(FAST_MATH_APPROVED_SKIPS),
          [&](const char *approved) { return case_value == approved; })) {
    ++stats().failed;
    std::printf("  FAIL: unapproved fast-math skip [%s]\n", case_name);
  }
#endif
}

/**
 * @brief Snapshot of the global counter taken when a module starts.
 * @details Lets end_module report that module's tally as a delta from the
 * shared process-wide counter.
 */
struct ModuleScope {
  const char *name;   /**< Module name, echoed in the header and footer. */
  int passed_before;  /**< Global passed count captured at begin_module. */
  int failed_before;  /**< Global failed count captured at begin_module. */
  int skipped_before; /**< Global skipped count captured at begin_module. */
};

/**
 * @brief Prints a module header and captures the current counter baseline.
 * @param name Module name to print and store in the scope.
 * @return A ModuleScope holding the name and baseline counters.
 */
inline ModuleScope begin_module(const char *name) {
  std::printf("=== %s ===\n", name);
  fail_print_budget() = FailPrintBudget{};
  return {name, stats().passed, stats().failed, stats().skipped};
}

/**
 * @brief Prints the module's pass/fail delta since begin_module.
 * @param m The scope returned by begin_module for this module.
 * @return The module's failure count (delta since begin_module), or one if it
 * ran no assertions at all.
 */
inline int end_module(const ModuleScope &m) {
  int passed = stats().passed - m.passed_before;
  int failed = stats().failed - m.failed_before;
  int skipped = stats().skipped - m.skipped_before;
  // A module that ran no assertion did no work; count it as a failure so an
  // emptied runner goes red, not green.
  if (passed + failed == 0) {
    std::printf("=== %s: NO ASSERTIONS RAN — counting as FAILURE ===\n",
                m.name);
    return 1;
  }
  const int suppressed = fail_print_budget().suppressed;
  if (suppressed > 0)
    std::printf(
        "  ... %d further FAIL line(s) suppressed (cap %d per module)\n",
        suppressed, FAIL_PRINT_CAP);
  if (skipped > 0)
    std::printf("=== %s: %d passed, %d failed, %d SKIPPED ===\n", m.name,
                passed, failed, skipped);
  else
    std::printf("=== %s: %d passed, %d failed ===\n", m.name, passed, failed);
  return failed;
}

} // namespace hs_test

#define HS_CTX_JOIN_INNER(a, b) a##b
#define HS_CTX_JOIN(a, b) HS_CTX_JOIN_INNER(a, b)
// Failures in the enclosing block print labels for the outermost `CONTEXT_CAP`
// scopes. A label takes a name and up to two integer coordinates.
#define HS_CONTEXT(...)                                                        \
  const hs_test::ContextScope HS_CTX_JOIN(hs_ctx, __LINE__)(__VA_ARGS__)

/** @brief Forwards a module runner to its namespaced implementation. */
#define HS_FORWARD_MODULE(ns, fn)                                              \
  int fn() { return hs_test::ns::fn(); }

/** @brief Runs a case with its name and arguments in the assertion context. */
#define HS_RUN(test_case, ...)                                                 \
  do {                                                                         \
    HS_CONTEXT(#test_case __VA_OPT__("(" #__VA_ARGS__ ")"));                   \
    (test_case)(__VA_ARGS__);                                                  \
  } while (0)

// Boolean assertion behind HS_EXPECT_TRUE/HS_EXPECT_FALSE; comparison macros
// report through `report_cmp`, `report_near` and `report_near_rel`.
#define HS_EXPECT(cond, msg)                                                   \
  do {                                                                         \
    if (cond) {                                                                \
      ++hs_test::stats().passed;                                               \
    } else {                                                                   \
      ++hs_test::stats().failed;                                               \
      if (hs_test::claim_fail_print()) {                                       \
        std::printf("  FAIL [%s] %s:%d  %s", __func__, __FILE__, __LINE__,     \
                    msg);                                                      \
        hs_test::print_context();                                              \
        std::printf("\n");                                                     \
      }                                                                        \
    }                                                                          \
  } while (0)

// Near-equality with an absolute tolerance. Operands are captured as double so
// double-valued operands compare at full precision; a float-domain compare can
// invoke hs_test::approx(float,float,float) directly.
#define HS_EXPECT_NEAR(a, b, tol)                                              \
  do {                                                                         \
    double hs_lhs = (a);                                                       \
    double hs_rhs = (b);                                                       \
    hs_test::report_near(hs_lhs, hs_rhs, (tol),                                \
                         #a " ~= " #b " (tol=" #tol ")", __func__, __FILE__,   \
                         __LINE__);                                            \
  } while (0)
#define HS_EXPECT_NEAR_REL(a, b, rel_tol)                                      \
  do {                                                                         \
    double hs_lhs = (a);                                                       \
    double hs_rhs = (b);                                                       \
    hs_test::report_near_rel(hs_lhs, hs_rhs, (rel_tol),                        \
                             #a " ~= " #b " (rel_tol=" #rel_tol ")", __func__, \
                             __FILE__, __LINE__);                              \
  } while (0)
// Capture each operand once so loop-driven assertions don't re-evaluate side
// effects, then compare and (on failure) print both values. Two C strings
// would compare as addresses while the failure line prints their text, so that
// pair is rejected here and routed to HS_EXPECT_STREQ/HS_EXPECT_STRNE.
#define HS_EXPECT_CMP(a, b, op, opstr)                                         \
  HS_EXPECT_CMP_BY(a, b, hs_lhs op hs_rhs, opstr)
#define HS_EXPECT_CMP_BY(a, b, test, opstr)                                    \
  do {                                                                         \
    auto hs_lhs = (a);                                                         \
    auto hs_rhs = (b);                                                         \
    static_assert(!(hs_test::detail::IS_C_STRING<decltype(hs_lhs)> &&          \
                    hs_test::detail::IS_C_STRING<decltype(hs_rhs)>),           \
                  "comparing two C strings compares pointers; use "            \
                  "HS_EXPECT_STREQ or HS_EXPECT_STRNE");                       \
    hs_test::report_cmp(test, hs_lhs, hs_rhs, #a " " opstr " " #b, __func__,   \
                        __FILE__, __LINE__);                                   \
  } while (0)
// Content comparison for C strings, null-safe on either side.
#define HS_EXPECT_STR_CMP(a, b, negate, opstr)                                 \
  do {                                                                         \
    const char *hs_lhs = (a);                                                  \
    const char *hs_rhs = (b);                                                  \
    hs_test::report_cmp(negate hs_test::str_equal(hs_lhs, hs_rhs), hs_lhs,     \
                        hs_rhs, #a " " opstr " " #b, __func__, __FILE__,       \
                        __LINE__);                                             \
  } while (0)
#define HS_EXPECT_TRUE(cond) HS_EXPECT((cond), #cond)
#define HS_EXPECT_FALSE(cond) HS_EXPECT(!(cond), "!(" #cond ")")
#define HS_EXPECT_EQ(a, b)                                                     \
  HS_EXPECT_CMP_BY(a, b, hs_test::values_equal(hs_lhs, hs_rhs), "==")
#define HS_EXPECT_NE(a, b) HS_EXPECT_CMP(a, b, !=, "!=")
#define HS_EXPECT_LT(a, b) HS_EXPECT_CMP(a, b, <, "<")
#define HS_EXPECT_LE(a, b) HS_EXPECT_CMP(a, b, <=, "<=")
#define HS_EXPECT_GT(a, b) HS_EXPECT_CMP(a, b, >, ">")
#define HS_EXPECT_GE(a, b) HS_EXPECT_CMP(a, b, >=, ">=")
#define HS_EXPECT_STREQ(a, b) HS_EXPECT_STR_CMP(a, b, , "streq")
#define HS_EXPECT_STRNE(a, b) HS_EXPECT_STR_CMP(a, b, !, "strne")
// Fatal size check for a case that indexes a container afterwards: records the
// comparison like HS_EXPECT_EQ, then returns from the enclosing void case on a
// mismatch so the indexing that follows cannot read past the end.
#define HS_EXPECT_SIZE_OR_RETURN(container, expected)                          \
  do {                                                                         \
    const std::size_t hs_size = (container).size();                            \
    const std::size_t hs_want = static_cast<std::size_t>(expected);            \
    hs_test::report_cmp(hs_size == hs_want, hs_size, hs_want,                  \
                        #container ".size() == " #expected, __func__,          \
                        __FILE__, __LINE__);                                   \
    if (hs_size != hs_want)                                                    \
      return;                                                                  \
  } while (0)

#define HS_EXPECT_MIN_SIZE_OR_RETURN(container, minimum)                       \
  do {                                                                         \
    const std::size_t hs_size = (container).size();                            \
    const std::size_t hs_want = static_cast<std::size_t>(minimum);             \
    hs_test::report_cmp(hs_size >= hs_want, hs_size, hs_want,                  \
                        #container ".size() >= " #minimum, __func__, __FILE__, \
                        __LINE__);                                             \
    if (hs_size < hs_want)                                                     \
      return;                                                                  \
  } while (0)
