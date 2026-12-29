/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Unit tests for StaticCircularBuffer.
 */
#pragma once

#include <concepts>
#include <iterator>
#include <memory>
#include <ranges>
#include <type_traits>
#include <utility>
#include "core/containers/static_circular_buffer.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace scb_tests {

// ============================================================================
// Compile-time conformance
// ============================================================================

namespace conformance {

using Buf = StaticCircularBuffer<int, 4>;

// Container member types.
static_assert(std::is_same_v<Buf::value_type, int>);
static_assert(std::is_same_v<Buf::reference, int &>);
static_assert(std::is_same_v<Buf::const_reference, const int &>);
static_assert(std::is_same_v<Buf::pointer, int *>);
static_assert(std::is_same_v<Buf::const_pointer, const int *>);
static_assert(std::is_signed_v<Buf::difference_type>);
static_assert(std::is_unsigned_v<Buf::size_type>);
static_assert(
    std::is_same_v<Buf::difference_type,
                   std::iterator_traits<Buf::iterator>::difference_type>);
static_assert(
    std::is_same_v<Buf::value_type,
                   std::iterator_traits<Buf::const_iterator>::value_type>);

// Container: default/copy construction, equality, swap, and a random-access range whose
// iterator converts to const_iterator.
static_assert(std::default_initializable<Buf>);
static_assert(std::copyable<Buf>);
static_assert(std::equality_comparable<Buf>);
static_assert(std::swappable<Buf>);
static_assert(std::convertible_to<Buf::iterator, Buf::const_iterator>);
static_assert(std::random_access_iterator<Buf::iterator>);
static_assert(std::random_access_iterator<Buf::const_iterator>);
static_assert(std::ranges::random_access_range<Buf>);
static_assert(std::ranges::random_access_range<const Buf>);
static_assert(std::ranges::sized_range<Buf>);

// ReversibleContainer: the reverse iterators are themselves random-access.
static_assert(std::is_same_v<Buf::reverse_iterator,
                             std::reverse_iterator<Buf::iterator>>);
static_assert(std::is_same_v<Buf::const_reverse_iterator,
                             std::reverse_iterator<Buf::const_iterator>>);
static_assert(std::random_access_iterator<Buf::reverse_iterator>);
static_assert(std::random_access_iterator<Buf::const_reverse_iterator>);

// Container observers, callable on a const buffer with the required return types.
static_assert(
    std::is_same_v<decltype(std::declval<const Buf &>().empty()), bool>);
static_assert(std::is_same_v<decltype(std::declval<const Buf &>().size()),
                             Buf::size_type>);
static_assert(std::is_same_v<decltype(std::declval<const Buf &>().max_size()),
                             Buf::size_type>);

} // namespace conformance

// ============================================================================
// Construction
// ============================================================================

/**
 * @brief Verifies a freshly constructed buffer is empty, reports zero size,
 *        full capacity, and has begin() == end().
 */
inline void test_default_state() {
  StaticCircularBuffer<int, 8> buf;
  HS_EXPECT_TRUE(buf.is_empty());
  HS_EXPECT_FALSE(buf.is_full());
  HS_EXPECT_EQ(buf.size(), (size_t)0);
  HS_EXPECT_EQ(buf.capacity(), (size_t)8);
  HS_EXPECT_EQ(buf.begin(), buf.end());
}

/**
 * @brief Verifies an initializer list smaller than capacity populates the
 *        buffer in order.
 */
inline void test_initializer_list_within_capacity() {
  StaticCircularBuffer<int, 4> buf{10, 20, 30};
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_FALSE(buf.is_full());
  HS_EXPECT_EQ(buf[0], 10);
  HS_EXPECT_EQ(buf[1], 20);
  HS_EXPECT_EQ(buf[2], 30);
  HS_EXPECT_EQ(buf.front(), 10);
  HS_EXPECT_EQ(buf.back(), 30);
}

/**
 * @brief Verifies an initializer list filling the buffer exactly to capacity.
 */
inline void test_initializer_list_at_capacity() {
  StaticCircularBuffer<int, 3> buf{1, 2, 3};
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_TRUE(buf.is_full());
  HS_EXPECT_EQ(buf[0], 1);
  HS_EXPECT_EQ(buf[1], 2);
  HS_EXPECT_EQ(buf[2], 3);
  HS_EXPECT_EQ(buf.front(), 1);
  HS_EXPECT_EQ(buf.back(), 3);
}

// ============================================================================
// push_back / push_front basics
// ============================================================================

/**
 * @brief Verifies push_back appends to the tail and elements stay in insertion
 *        order.
 */
inline void test_push_back_order() {
  StaticCircularBuffer<int, 4> buf;
  buf.push_back(1);
  buf.push_back(2);
  buf.push_back(3);
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_EQ(buf[0], 1);
  HS_EXPECT_EQ(buf[1], 2);
  HS_EXPECT_EQ(buf[2], 3);
  HS_EXPECT_EQ(buf.front(), 1);
  HS_EXPECT_EQ(buf.back(), 3);
  HS_EXPECT_FALSE(buf.is_empty());
  HS_EXPECT_FALSE(buf.is_full());
}

/**
 * @brief Verifies pushing exactly capacity items marks the buffer full.
 */
inline void test_push_back_fills_to_capacity() {
  StaticCircularBuffer<int, 3> buf;
  buf.push_back(1);
  buf.push_back(2);
  buf.push_back(3);
  HS_EXPECT_TRUE(buf.is_full());
  HS_EXPECT_EQ(buf.size(), (size_t)3);
}

/**
 * @brief Verifies push_back past capacity drops the oldest (front) element.
 */
inline void test_push_back_overflow_drops_oldest() {
  StaticCircularBuffer<int, 3> buf;
  for (int i = 1; i <= 5; ++i)
    buf.push_back(i);
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_EQ(buf[0], 3);
  HS_EXPECT_EQ(buf[1], 4);
  HS_EXPECT_EQ(buf[2], 5);
  HS_EXPECT_EQ(buf.front(), 3);
  HS_EXPECT_EQ(buf.back(), 5);
}

/**
 * @brief Verifies push_front prepends to the head so the most recently pushed
 *        item is at front.
 */
inline void test_push_front_order() {
  StaticCircularBuffer<int, 4> buf;
  buf.push_front(1);
  buf.push_front(2);
  buf.push_front(3);
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_EQ(buf.front(), 3);
  HS_EXPECT_EQ(buf.back(), 1);
  HS_EXPECT_EQ(buf[0], 3);
  HS_EXPECT_EQ(buf[1], 2);
  HS_EXPECT_EQ(buf[2], 1);
}

/**
 * @brief Verifies push_front past capacity evicts the tail so the newest 3
 *        items survive with the latest push at front.
 */
inline void test_push_front_overflow_drops_back() {
  StaticCircularBuffer<int, 3> buf;
  for (int i = 1; i <= 5; ++i)
    buf.push_front(i);
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_EQ(buf.front(), 5);
  HS_EXPECT_EQ(buf.back(), 3);
  HS_EXPECT_EQ(buf[0], 5);
  HS_EXPECT_EQ(buf[1], 4);
  HS_EXPECT_EQ(buf[2], 3);
}

/** @brief Verifies the capacity-one ring across replacement and removal. */
inline void test_capacity_one() {
  StaticCircularBuffer<int, 1> buf;
  buf.push_back(1);
  HS_EXPECT_TRUE(buf.is_full());
  HS_EXPECT_EQ(buf.front(), 1);
  HS_EXPECT_EQ(buf.back(), 1);

  buf.push_back(2);
  HS_EXPECT_EQ(buf.size(), size_t(1));
  HS_EXPECT_EQ(buf[0], 2);
  buf.push_front(3);
  HS_EXPECT_EQ(buf.front(), 3);
  HS_EXPECT_EQ(buf.back(), 3);

  buf.pop_front();
  HS_EXPECT_TRUE(buf.is_empty());
  buf.push_front(4);
  buf.pop_back();
  HS_EXPECT_TRUE(buf.is_empty());
}

/**
 * @brief Verifies push_back accepts an rvalue (move) overload.
 */
inline void test_push_back_rvalue() {
  StaticCircularBuffer<std::unique_ptr<int>, 4> buf;
  auto x = std::make_unique<int>(7);
  buf.push_back(std::move(x));
  HS_EXPECT_TRUE(x == nullptr);
  HS_EXPECT_EQ(buf.size(), (size_t)1);
  HS_EXPECT_EQ(*buf[0], 7);
}

/**
 * @brief Verifies push_front accepts an rvalue (move) overload.
 */
inline void test_push_front_rvalue() {
  StaticCircularBuffer<std::unique_ptr<int>, 4> buf;
  auto x = std::make_unique<int>(99);
  buf.push_front(std::move(x));
  HS_EXPECT_TRUE(x == nullptr);
  HS_EXPECT_EQ(buf.size(), (size_t)1);
  HS_EXPECT_EQ(*buf[0], 99);
}

/** @brief Verifies a refused push preserves the full buffer. */
inline void test_try_push_back_preserves_full_buffer() {
  StaticCircularBuffer<int, 2> buffer;
  const int FIRST = 7;
  HS_EXPECT_TRUE(buffer.try_push_back(FIRST));
  HS_EXPECT_TRUE(buffer.try_push_back(9));
  HS_EXPECT_FALSE(buffer.try_push_back(11));
  HS_EXPECT_EQ(buffer.front(), 7);
  HS_EXPECT_EQ(buffer.back(), 9);
  buffer.pop_front();
  HS_EXPECT_TRUE(buffer.try_push_back(13));
  HS_EXPECT_EQ(buffer.front(), 9);
  HS_EXPECT_EQ(buffer.back(), 13);
  StaticCircularBuffer<std::unique_ptr<int>, 1> owning;
  HS_EXPECT_TRUE(owning.try_push_back(std::make_unique<int>(7)));
  auto payload = std::make_unique<int>(11);
  HS_EXPECT_FALSE(owning.try_push_back(std::move(payload)));
  HS_EXPECT_TRUE(payload != nullptr);
  if (payload)
    HS_EXPECT_EQ(*payload, 11);
  HS_EXPECT_EQ(*owning.front(), 7);
}

// ============================================================================
// emplace_back / emplace_front
// ============================================================================

/**
 * @brief Default- and value-constructible 2D point used to test in-place
 *        construction.
 */
struct Pt {
  int x, y; /**< Cartesian coordinates of the point. */
  /**
   * @brief Default-constructs the point at the origin (0, 0).
   */
  Pt() : x(0), y(0) {}
  /**
   * @brief Constructs the point at (a, b).
   * @param a X coordinate.
   * @param b Y coordinate.
   */
  Pt(int a, int b) : x(a), y(b) {}
};

/**
 * @brief Verifies emplace_back constructs the element in place and returns a
 *        reference to it.
 */
inline void test_emplace_back_constructs_in_place() {
  StaticCircularBuffer<Pt, 4> buf;
  Pt &ref = buf.emplace_back(3, 4);
  HS_EXPECT_EQ(ref.x, 3);
  HS_EXPECT_EQ(ref.y, 4);
  HS_EXPECT_EQ(buf.size(), (size_t)1);
  HS_EXPECT_EQ(buf[0].x, 3);
  HS_EXPECT_EQ(buf[0].y, 4);
}

/**
 * @brief Verifies emplace_front constructs the element in place at the head and
 *        returns it.
 */
inline void test_emplace_front_constructs_in_place() {
  StaticCircularBuffer<Pt, 4> buf;
  buf.emplace_back(1, 1);
  Pt &ref = buf.emplace_front(9, 8);
  HS_EXPECT_EQ(ref.x, 9);
  HS_EXPECT_EQ(ref.y, 8);
  HS_EXPECT_EQ(buf.size(), (size_t)2);
  HS_EXPECT_EQ(buf.front().x, 9);
  HS_EXPECT_EQ(buf.back().x, 1);
}

/**
 * @brief Constructible but non-assignable type.
 */
struct EmplaceOnly {
  int x, y; /**< Stored coordinate pair. */
  /**
   * @brief Default-constructs with sentinel coordinates (-1, -1).
   */
  EmplaceOnly() : x(-1), y(-1) {}
  /**
   * @brief Constructs at (a, b).
   * @param a X coordinate.
   * @param b Y coordinate.
   */
  EmplaceOnly(int a, int b) : x(a), y(b) {}
  EmplaceOnly(const EmplaceOnly &) = default;
  EmplaceOnly &operator=(const EmplaceOnly &) = delete;
  EmplaceOnly &operator=(EmplaceOnly &&) = delete;
};

/**
 * @brief Verifies emplace_back/emplace_front work for a type with no assignment
 *        operator, proving they construct in place.
 */
inline void test_emplace_constructs_non_assignable_type() {
  StaticCircularBuffer<EmplaceOnly, 3> buf;
  EmplaceOnly &b = buf.emplace_back(3, 4);
  HS_EXPECT_EQ(b.x, 3);
  HS_EXPECT_EQ(b.y, 4);
  EmplaceOnly &f = buf.emplace_front(7, 9);
  HS_EXPECT_EQ(f.x, 7);
  HS_EXPECT_EQ(buf.size(), (size_t)2);
  HS_EXPECT_EQ(buf.front().x, 7);
  HS_EXPECT_EQ(buf.back().x, 3);
}

/**
 * @brief Element that tallies its own constructions and destructions.
 */
struct LifetimeCounted {
  static inline int constructed = 0; /**< Constructor calls since reset(). */
  static inline int destroyed = 0;   /**< Destructor calls since reset(). */
  int value;                         /**< Payload the assertions read back. */
  /**
   * @brief Constructs carrying @p v.
   * @param v Payload value; zero when default-constructed.
   */
  explicit LifetimeCounted(int v = 0) : value(v) { ++constructed; }
  /**
   * @brief Copies the payload and counts as a construction.
   * @param other Source instance.
   */
  LifetimeCounted(const LifetimeCounted &other) : value(other.value) {
    ++constructed;
  }
  /**
   * @brief Defaulted copy assignment.
   * @param other Source instance.
   * @return Reference to this.
   */
  LifetimeCounted &operator=(const LifetimeCounted &other) = default;
  /** @brief Counts the destruction. */
  ~LifetimeCounted() { ++destroyed; }
  /** @brief Zeroes both tallies. */
  static void reset() {
    constructed = 0;
    destroyed = 0;
  }
};

/**
 * @brief Verifies emplace_back past capacity destroys the evicted element and
 *        rebuilds the slot in place.
 */
inline void test_emplace_back_eviction_rebuilds_slot() {
  LifetimeCounted::reset();
  StaticCircularBuffer<LifetimeCounted, 3> buf;
  // The backing array default-constructs every slot up front.
  const int base = LifetimeCounted::constructed;
  HS_EXPECT_EQ(LifetimeCounted::destroyed, 0);

  for (int i = 1; i <= 3; ++i)
    buf.emplace_back(i);
  HS_EXPECT_TRUE(buf.is_full());
  HS_EXPECT_EQ(LifetimeCounted::constructed - base, 3);
  HS_EXPECT_EQ(LifetimeCounted::destroyed, 3);

  LifetimeCounted &ref = buf.emplace_back(4);
  HS_EXPECT_EQ(ref.value, 4);
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_EQ(buf[0].value, 2);
  HS_EXPECT_EQ(buf[1].value, 3);
  HS_EXPECT_EQ(buf[2].value, 4);
  HS_EXPECT_EQ(buf.front().value, 2);
  HS_EXPECT_EQ(buf.back().value, 4);
  HS_EXPECT_EQ(LifetimeCounted::constructed - base, 4);
  HS_EXPECT_EQ(LifetimeCounted::destroyed, 4);
}

/**
 * @brief Verifies emplace_front past capacity evicts the tail and rebuilds the
 *        reclaimed slot in place.
 */
inline void test_emplace_front_eviction_rebuilds_slot() {
  LifetimeCounted::reset();
  StaticCircularBuffer<LifetimeCounted, 3> buf;
  const int base = LifetimeCounted::constructed;

  for (int i = 1; i <= 3; ++i)
    buf.emplace_front(i);
  HS_EXPECT_TRUE(buf.is_full());
  HS_EXPECT_EQ(LifetimeCounted::constructed - base, 3);
  HS_EXPECT_EQ(LifetimeCounted::destroyed, 3);

  LifetimeCounted &ref = buf.emplace_front(4);
  HS_EXPECT_EQ(ref.value, 4);
  HS_EXPECT_EQ(buf.size(), (size_t)3);
  HS_EXPECT_EQ(buf[0].value, 4);
  HS_EXPECT_EQ(buf[1].value, 3);
  HS_EXPECT_EQ(buf[2].value, 2);
  HS_EXPECT_EQ(buf.front().value, 4);
  HS_EXPECT_EQ(buf.back().value, 2);
  HS_EXPECT_EQ(LifetimeCounted::constructed - base, 4);
  HS_EXPECT_EQ(LifetimeCounted::destroyed, 4);
}

// ============================================================================
// pop_front / pop_back / clear
// ============================================================================

/**
 * @brief Verifies pop_front removes the front (oldest) element.
 */
inline void test_pop_front_removes_front() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3};
  buf.pop_front();
  HS_EXPECT_EQ(buf.size(), (size_t)2);
  HS_EXPECT_EQ(buf.front(), 2);
  HS_EXPECT_EQ(buf.back(), 3);
}

/**
 * @brief Verifies pop_back removes the back (newest) element.
 */
inline void test_pop_back_removes_last() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3};
  buf.pop_back();
  HS_EXPECT_EQ(buf.size(), (size_t)2);
  HS_EXPECT_EQ(buf.front(), 1);
  HS_EXPECT_EQ(buf.back(), 2);
}

/**
 * @brief Verifies pop_front and pop_back on an empty buffer are no-ops.
 */
inline void test_pop_on_empty_is_noop() {
  StaticCircularBuffer<int, 4> buf;
  buf.pop_front();
  buf.pop_back();
  HS_EXPECT_TRUE(buf.is_empty());
  HS_EXPECT_EQ(buf.size(), (size_t)0);
}

/**
 * @brief Verifies clear empties the buffer (size 0) without changing capacity,
 *        and the buffer stays usable afterward.
 */
inline void test_clear_empties_buffer() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3};
  buf.clear();
  HS_EXPECT_TRUE(buf.is_empty());
  HS_EXPECT_EQ(buf.size(), (size_t)0);
  HS_EXPECT_EQ(buf.capacity(), (size_t)4);
  HS_EXPECT_FALSE(buf.is_full());

  buf.push_back(42);
  HS_EXPECT_EQ(buf.size(), (size_t)1);
  HS_EXPECT_EQ(buf[0], 42);
}

/**
 * @brief Interleaved pushes and pops wrap the indices and leave the two most
 *        recent pushes in order.
 */
inline void test_alternating_push_pop_wraps() {
  StaticCircularBuffer<int, 3> buf;
  for (int i = 0; i < 10; ++i) {
    buf.push_back(i);
    if (i % 2 == 1)
      buf.pop_front();
  }
  // Final window after the wrap: push 9 fills [7,8,9], then the i=9 pop drops 7.
  HS_EXPECT_EQ(buf.size(), (size_t)2);
  HS_EXPECT_EQ(buf.front(), 8);
  HS_EXPECT_EQ(buf.back(), 9);
  HS_EXPECT_EQ(buf[0], 8);
  HS_EXPECT_EQ(buf[1], 9);
}

// ============================================================================
// Iterators
// ============================================================================

/**
 * @brief Verifies begin()..end() iteration visits every element in logical
 *        (front-to-back) order.
 */
inline void test_iterator_traversal() {
  StaticCircularBuffer<int, 4> buf{10, 20, 30};
  int expected = 10;
  int count = 0;
  for (auto it = buf.begin(); it != buf.end(); ++it) {
    HS_EXPECT_EQ(*it, expected);
    expected += 10;
    ++count;
  }
  HS_EXPECT_EQ(count, 3);
}

/**
 * @brief Verifies the nested iterator and const_iterator types are publicly
 *        nameable from outside the class (not just usable via `auto`), and that
 *        const_iterator is constructible from a non-const iterator.
 */
inline void test_iterator_types_are_public() {
  using Buf = StaticCircularBuffer<int, 4>;
  Buf buf{10, 20, 30};
  int expected = 10;
  for (Buf::iterator it = buf.begin(); it != buf.end(); ++it) {
    HS_EXPECT_EQ(*it, expected);
    expected += 10;
  }
  const Buf &cbuf = buf;
  Buf::const_iterator cit = cbuf.begin();
  HS_EXPECT_EQ(*cit, 10);
  Buf::const_iterator from_mut = buf.begin();
  HS_EXPECT_EQ(*from_mut, 10);
}

/**
 * @brief Verifies the buffer works with a range-based for loop.
 */
inline void test_iterator_range_for() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3, 4};
  int sum = 0;
  for (int x : buf)
    sum += x;
  HS_EXPECT_EQ(sum, 10);
}

/**
 * @brief Verifies std::distance(begin, end) equals size().
 */
inline void test_iterator_distance_matches_size() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3};
  HS_EXPECT_EQ(std::distance(buf.begin(), buf.end()), (std::ptrdiff_t)3);
}

/**
 * @brief Verifies the iterator supports random-access operations: +, -, +=, -=,
 *        [], and end-begin.
 */
inline void test_iterator_random_access() {
  StaticCircularBuffer<int, 4> buf{10, 20, 30, 40};
  auto it = buf.begin();
  HS_EXPECT_EQ(*(it + 2), 30);
  HS_EXPECT_EQ(it[3], 40);
  it += 2;
  HS_EXPECT_EQ(*it, 30);
  it -= 1;
  HS_EXPECT_EQ(*it, 20);
  auto end = buf.end();
  HS_EXPECT_EQ(end - buf.begin(), (std::ptrdiff_t)4);
  HS_EXPECT_EQ(*(buf.end() - 1), 40);
  HS_EXPECT_EQ(*(2 + buf.begin()), 30);
  HS_EXPECT_EQ(*(buf.rbegin() + 1), 30);
  it = buf.begin() + 2;
  const auto before_decrement = it--;
  HS_EXPECT_EQ(*before_decrement, 30);
  HS_EXPECT_EQ(*it, 20);
  const auto before_increment = it++;
  HS_EXPECT_EQ(*before_increment, 20);
  HS_EXPECT_EQ(*it, 30);
}

/**
 * @brief Verifies the iterator supports the full set of relational and equality
 *        comparisons.
 */
inline void test_iterator_comparisons() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3};
  auto a = buf.begin();
  auto b = buf.begin() + 1;
  HS_EXPECT_TRUE(a < b);
  HS_EXPECT_FALSE(b < a);
  HS_EXPECT_FALSE(a < a);
  HS_EXPECT_TRUE(b > a);
  HS_EXPECT_FALSE(a > b);
  HS_EXPECT_FALSE(a > a);
  HS_EXPECT_TRUE(a <= a);
  HS_EXPECT_TRUE(a <= b);
  HS_EXPECT_FALSE(b <= a);
  HS_EXPECT_TRUE(a >= a);
  HS_EXPECT_TRUE(b >= a);
  HS_EXPECT_FALSE(a >= b);
  HS_EXPECT_TRUE(a == buf.begin());
  HS_EXPECT_TRUE(a != b);
  HS_EXPECT_FALSE(a == b);
  StaticCircularBuffer<int, 4> other{1, 2, 3};
  HS_EXPECT_TRUE(a != other.begin());
  HS_EXPECT_FALSE(a == other.begin());
}

/**
 * @brief Verifies that when the head index has wrapped into the middle of the
 *        underlying array, iteration still visits all elements in logical order.
 */
inline void test_iterator_after_wrap() {
  StaticCircularBuffer<int, 3> buf;
  for (int i = 1; i <= 5; ++i)
    buf.push_back(i); // ends as [3, 4, 5] logical
  int values[3] = {};
  int n = 0;
  for (int x : buf) {
    if (n < static_cast<int>(std::size(values)))
      values[n] = x;
    ++n;
  }
  HS_EXPECT_EQ(n, 3);
  HS_EXPECT_EQ(values[0], 3);
  HS_EXPECT_EQ(values[1], 4);
  HS_EXPECT_EQ(values[2], 5);
}

/**
 * @brief Verifies a const buffer yields const_iterators that traverse correctly,
 *        and a non-const iterator converts implicitly to a const_iterator.
 */
inline void test_const_iterator() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3};
  const auto &cref = buf;
  int sum = 0;
  for (auto it = cref.begin(); it != cref.end(); ++it)
    sum += *it;
  HS_EXPECT_EQ(sum, 6);

  auto ci = cref.begin();
  ci = buf.begin();
  HS_EXPECT_EQ(*ci, 1);
}

/**
 * @brief Verifies the iterator's operator-> accesses members of the pointed-to
 *        element.
 */
inline void test_iterator_arrow_operator() {
  StaticCircularBuffer<Pt, 4> buf;
  buf.emplace_back(7, 11);
  auto it = buf.begin();
  HS_EXPECT_EQ(it->x, 7);
  HS_EXPECT_EQ(it->y, 11);
}

/**
 * @brief Verifies cbegin()/cend() traverse a non-const buffer as const_iterators
 *        and agree with the const begin()/end() overloads.
 */
inline void test_cbegin_cend() {
  StaticCircularBuffer<int, 4> buf{1, 2, 3};
  StaticCircularBuffer<int, 4>::const_iterator it = buf.cbegin();
  HS_EXPECT_EQ(buf.cend() - buf.cbegin(), (std::ptrdiff_t)3);
  int sum = 0;
  for (; it != buf.cend(); ++it)
    sum += *it;
  HS_EXPECT_EQ(sum, 6);

  const auto &cref = buf;
  HS_EXPECT_TRUE(buf.cbegin() == cref.begin());
  HS_EXPECT_TRUE(buf.cend() == cref.end());
}

/**
 * @brief Verifies rbegin()/rend() walk the elements back-to-front, on both a
 *        mutable and a const buffer, and that crbegin()/crend() match.
 */
inline void test_reverse_iteration() {
  StaticCircularBuffer<int, 4> buf{10, 20, 30};
  int values[3] = {};
  int n = 0;
  for (auto it = buf.rbegin(); it != buf.rend(); ++it) {
    if (n < static_cast<int>(std::size(values)))
      values[n] = *it;
    ++n;
  }
  HS_EXPECT_EQ(n, 3);
  HS_EXPECT_EQ(values[0], 30);
  HS_EXPECT_EQ(values[1], 20);
  HS_EXPECT_EQ(values[2], 10);

  HS_EXPECT_EQ(buf.rend() - buf.rbegin(), (std::ptrdiff_t)3);
  *buf.rbegin() = 99;
  HS_EXPECT_EQ(buf.back(), 99);

  const auto &cref = buf;
  int csum = 0;
  for (auto it = cref.rbegin(); it != cref.rend(); ++it)
    csum += *it;
  HS_EXPECT_EQ(csum, 129);
  HS_EXPECT_EQ(*buf.crbegin(), 99);
  HS_EXPECT_EQ(buf.crend() - buf.crbegin(), (std::ptrdiff_t)3);
}

/**
 * @brief Verifies reverse iteration still visits logical order when head has
 *        wrapped into the middle of the backing array.
 */
inline void test_reverse_iteration_after_wrap() {
  StaticCircularBuffer<int, 3> buf;
  for (int i = 1; i <= 5; ++i)
    buf.push_back(i); // ends as [3, 4, 5] logical, head == 2
  HS_EXPECT_FALSE(buf.is_linear());
  int values[3] = {};
  int n = 0;
  for (auto it = buf.crbegin(); it != buf.crend(); ++it) {
    if (n < static_cast<int>(std::size(values)))
      values[n] = *it;
    ++n;
  }
  HS_EXPECT_EQ(n, 3);
  HS_EXPECT_EQ(values[0], 5);
  HS_EXPECT_EQ(values[1], 4);
  HS_EXPECT_EQ(values[2], 3);
}

// ============================================================================
// Container surface: empty / max_size / swap / equality
// ============================================================================

/**
 * @brief Verifies empty() tracks is_empty() across fill and drain.
 */
inline void test_empty_matches_is_empty() {
  StaticCircularBuffer<int, 4> buf;
  HS_EXPECT_TRUE(buf.empty());
  HS_EXPECT_EQ(buf.empty(), buf.is_empty());
  HS_EXPECT_TRUE(buf.begin() == buf.end());

  buf.push_back(1);
  HS_EXPECT_FALSE(buf.empty());
  HS_EXPECT_EQ(buf.empty(), buf.is_empty());

  buf.pop_front();
  HS_EXPECT_TRUE(buf.empty());
}

/**
 * @brief Verifies max_size() reports the fixed capacity and does not move as the
 *        buffer fills.
 */
inline void test_max_size_is_capacity() {
  StaticCircularBuffer<int, 5> buf;
  HS_EXPECT_EQ(buf.max_size(), (size_t)5);
  HS_EXPECT_EQ(buf.max_size(), buf.capacity());
  for (int i = 0; i < 7; ++i)
    buf.push_back(i);
  HS_EXPECT_EQ(buf.max_size(), (size_t)5);
  HS_EXPECT_EQ(buf.size(), (size_t)5);
}

/**
 * @brief Verifies member swap and the ADL-findable free swap exchange contents,
 *        including between buffers of different sizes.
 */
inline void test_swap_exchanges_contents() {
  StaticCircularBuffer<int, 4> a{1, 2, 3};
  StaticCircularBuffer<int, 4> b{7, 8};

  a.swap(b);
  HS_EXPECT_EQ(a.size(), (size_t)2);
  HS_EXPECT_EQ(a[0], 7);
  HS_EXPECT_EQ(a[1], 8);
  HS_EXPECT_EQ(b.size(), (size_t)3);
  HS_EXPECT_EQ(b[0], 1);
  HS_EXPECT_EQ(b[2], 3);

  using std::swap;
  swap(a, b); // ADL picks the hidden friend
  HS_EXPECT_EQ(a.size(), (size_t)3);
  HS_EXPECT_EQ(a[0], 1);
  HS_EXPECT_EQ(b.size(), (size_t)2);
  HS_EXPECT_EQ(b[0], 7);
}

/** @brief Emplacement, wrapped swap and iterators bypass overloaded address-of. */
inline void test_deleted_address_of() {
  struct Value {
    int value;
    Value() = default;
    explicit Value(int n) : value(n) {}
    Value *operator&() = delete;
    const Value *operator&() const = delete;
  };
  static_assert(std::is_trivially_copyable_v<Value>);
  StaticCircularBuffer<Value, 2> wrapped;
  wrapped.emplace_back(1);
  wrapped.emplace_back(2);
  wrapped.emplace_back(3);
  StaticCircularBuffer<Value, 2> linear;
  linear.emplace_front(4);
  wrapped.swap(linear);
  HS_EXPECT_EQ(wrapped.begin()->value, 4);
  HS_EXPECT_EQ(linear.cbegin()->value, 2);
  HS_EXPECT_EQ(linear.back().value, 3);
}

/** @brief Nontrivial element that counts swaps. */
struct SwapProbe {
  static inline int swaps = 0;
  int value = 0;
  SwapProbe() = default;
  explicit SwapProbe(int value) : value(value) {}
  ~SwapProbe() {}
  friend void swap(SwapProbe &a, SwapProbe &b) {
    ++swaps;
    std::swap(a.value, b.value);
  }
};

/** @brief Nontrivial element swaps expose both array swap and buffer ADL. */
inline void test_nontrivial_swap_after_wrap_and_adl() {
  static_assert(!std::is_trivially_copyable_v<SwapProbe>);
  StaticCircularBuffer<SwapProbe, 3> wrapped;
  for (int i = 1; i <= 5; ++i)
    wrapped.emplace_back(i);
  StaticCircularBuffer<SwapProbe, 3> linear;
  linear.emplace_back(9);
  SwapProbe::swaps = 0;
  wrapped.swap(linear);
  HS_EXPECT_EQ(SwapProbe::swaps, 3);
  HS_EXPECT_EQ(wrapped.size(), size_t{1});
  HS_EXPECT_EQ(wrapped[0].value, 9);
  HS_EXPECT_EQ(linear.size(), size_t{3});
  for (int i = 0; i < 3; ++i)
    HS_EXPECT_EQ(linear[i].value, i + 3);
  SwapProbe::swaps = 0;
  using std::swap;
  swap(wrapped, linear);
  HS_EXPECT_EQ(SwapProbe::swaps, 3);
  HS_EXPECT_EQ(linear.size(), size_t{1});
  HS_EXPECT_EQ(linear[0].value, 9);
  HS_EXPECT_EQ(wrapped.size(), size_t{3});
  for (int i = 0; i < 3; ++i)
    HS_EXPECT_EQ(wrapped[i].value, i + 3);
}

/** @brief Wrapped buffers preserve logical order across swap and append. */
inline void test_swap_after_wrap() {
  StaticCircularBuffer<int, 3> wrapped;
  for (int i = 1; i <= 5; ++i)
    wrapped.push_back(i); // [3, 4, 5], head == 2
  StaticCircularBuffer<int, 3> linear{9};

  wrapped.swap(linear);
  HS_EXPECT_EQ(wrapped.size(), (size_t)1);
  HS_EXPECT_EQ(wrapped[0], 9);
  HS_EXPECT_EQ(linear.size(), (size_t)3);
  HS_EXPECT_EQ(linear[0], 3);
  HS_EXPECT_EQ(linear[1], 4);
  HS_EXPECT_EQ(linear[2], 5);

  wrapped.push_back(10);
  linear.push_back(6);
  HS_EXPECT_TRUE((wrapped == StaticCircularBuffer<int, 3>{9, 10}));
  HS_EXPECT_TRUE((linear == StaticCircularBuffer<int, 3>{4, 5, 6}));
}

/**
 * @brief Verifies operator==/!= compare the live run elementwise and ignore both
 *        the head offset and the dead slots outside it.
 */
inline void test_equality_compares_live_run() {
  StaticCircularBuffer<int, 4> a{1, 2, 3};
  StaticCircularBuffer<int, 4> b{1, 2, 3};
  HS_EXPECT_TRUE(a == b);
  HS_EXPECT_FALSE(a != b);

  b[1] = 99;
  HS_EXPECT_FALSE(a == b);
  HS_EXPECT_TRUE(a != b);

  StaticCircularBuffer<int, 4> shorter{1, 2};
  HS_EXPECT_TRUE(a != shorter);

  StaticCircularBuffer<int, 4> empty_a;
  StaticCircularBuffer<int, 4> empty_b{5, 6};
  empty_b.clear();
  HS_EXPECT_TRUE(empty_a == empty_b);

  // Same logical contents reached through a wrap: head differs, equality does not.
  StaticCircularBuffer<int, 3> rolled;
  for (int i = 1; i <= 5; ++i)
    rolled.push_back(i); // [3, 4, 5], head == 2
  StaticCircularBuffer<int, 3> fresh{3, 4, 5};
  HS_EXPECT_FALSE(rolled.is_linear());
  HS_EXPECT_TRUE(rolled == fresh);
}

// ============================================================================
// operator[] mutation
// ============================================================================

/**
 * @brief Verifies operator[] returns a mutable reference, allowing in-place
 *        element assignment.
 */
inline void test_index_assignment() {
  StaticCircularBuffer<int, 4> buf{10, 20, 30};
  buf[1] = 99;
  HS_EXPECT_EQ(buf[1], 99);
  HS_EXPECT_EQ(buf.front(), 10);
  HS_EXPECT_EQ(buf.back(), 30);
}

// ============================================================================
// for_each / is_linear
// ============================================================================

/**
 * @brief Verifies for_each visits every live element front-to-back with
 *        ascending logical indices.
 */
inline void test_for_each_visits_front_to_back() {
  StaticCircularBuffer<int, 4> buf{10, 20, 30};
  int values[4] = {};
  uint32_t indices[4] = {};
  int n = 0;
  buf.for_each([&](const int &v, uint32_t i) {
    if (n < static_cast<int>(std::size(values))) {
      values[n] = v;
      indices[n] = i;
    }
    ++n;
  });
  HS_EXPECT_EQ(n, 3);
  HS_EXPECT_EQ(values[0], 10);
  HS_EXPECT_EQ(values[1], 20);
  HS_EXPECT_EQ(values[2], 30);
  HS_EXPECT_EQ(indices[0], (uint32_t)0);
  HS_EXPECT_EQ(indices[1], (uint32_t)1);
  HS_EXPECT_EQ(indices[2], (uint32_t)2);
}

/**
 * @brief Verifies for_each on a wrapped buffer agrees with operator[].
 */
inline void test_for_each_after_wrap_matches_indexing() {
  StaticCircularBuffer<int, 3> buf;
  for (int i = 1; i <= 5; ++i)
    buf.push_back(i); // ends as [3, 4, 5] logical, head == 2
  HS_EXPECT_FALSE(buf.is_linear());

  int values[3] = {};
  int n = 0;
  buf.for_each([&](const int &v, uint32_t i) {
    if (n < static_cast<int>(std::size(values)))
      values[n] = v;
    if (i < buf.size())
      HS_EXPECT_EQ(v, buf[i]);
    else
      HS_EXPECT_TRUE(i < buf.size());
    ++n;
  });
  HS_EXPECT_EQ(n, 3);
  HS_EXPECT_EQ(values[0], 3);
  HS_EXPECT_EQ(values[1], 4);
  HS_EXPECT_EQ(values[2], 5);
}

/**
 * @brief Verifies for_each is a no-op on an empty buffer and traverses a
 *        const buffer.
 */
inline void test_for_each_empty_and_const() {
  StaticCircularBuffer<int, 4> empty;
  int calls = 0;
  empty.for_each([&](const int &, uint32_t) { ++calls; });
  HS_EXPECT_EQ(calls, 0);

  const StaticCircularBuffer<int, 4> filled{7, 8};
  int sum = 0;
  filled.for_each([&](const int &v, uint32_t) { sum += v; });
  HS_EXPECT_EQ(sum, 15);
}

/**
 * @brief Checks linearity and slot order through head shifts, clear, and
 * repopulation after popping to empty.
 * @details Only an eviction or a pop_front advances head; a push_front wraps it
 *          to the array end. clear() re-bases head to 0.
 */
inline void test_is_linear_tracks_head() {
  StaticCircularBuffer<int, 3> buf;
  HS_EXPECT_TRUE(buf.is_linear());

  for (int i = 1; i <= 3; ++i)
    buf.push_back(i); // fills to capacity without evicting
  HS_EXPECT_TRUE(buf.is_full());
  HS_EXPECT_TRUE(buf.is_linear());

  buf.push_back(4); // evicts the front, head -> 1
  HS_EXPECT_FALSE(buf.is_linear());

  buf.clear();
  HS_EXPECT_TRUE(buf.is_linear());

  buf.push_front(9); // head -> N - 1
  HS_EXPECT_FALSE(buf.is_linear());

  buf.clear();
  buf.push_back(1);
  buf.push_back(2);
  buf.pop_front(); // head -> 1
  HS_EXPECT_FALSE(buf.is_linear());
  buf.pop_back();
  HS_EXPECT_TRUE(buf.is_empty());
  buf.push_back(5);
  HS_EXPECT_EQ(buf[0], 5);
  HS_EXPECT_EQ(buf.front(), 5);
}

// ============================================================================
// Runner
// ============================================================================

/**
 * @brief Runs every StaticCircularBuffer test case.
 * @return The module's failure count (number of failed assertions).
 */
inline int run_static_circular_buffer_tests() {
  hs_test::ModuleFixture fixture("scb");

  HS_RUN(test_default_state);
  HS_RUN(test_initializer_list_within_capacity);
  HS_RUN(test_initializer_list_at_capacity);

  HS_RUN(test_push_back_order);
  HS_RUN(test_push_back_fills_to_capacity);
  HS_RUN(test_push_back_overflow_drops_oldest);
  HS_RUN(test_push_front_order);
  HS_RUN(test_push_front_overflow_drops_back);
  HS_RUN(test_capacity_one);
  HS_RUN(test_push_back_rvalue);
  HS_RUN(test_push_front_rvalue);
  HS_RUN(test_try_push_back_preserves_full_buffer);

  HS_RUN(test_emplace_back_constructs_in_place);
  HS_RUN(test_emplace_front_constructs_in_place);
  HS_RUN(test_emplace_constructs_non_assignable_type);
  HS_RUN(test_emplace_back_eviction_rebuilds_slot);
  HS_RUN(test_emplace_front_eviction_rebuilds_slot);

  HS_RUN(test_pop_front_removes_front);
  HS_RUN(test_pop_back_removes_last);
  HS_RUN(test_pop_on_empty_is_noop);
  HS_RUN(test_clear_empties_buffer);
  HS_RUN(test_alternating_push_pop_wraps);

  HS_RUN(test_iterator_traversal);
  HS_RUN(test_iterator_types_are_public);
  HS_RUN(test_iterator_range_for);
  HS_RUN(test_iterator_distance_matches_size);
  HS_RUN(test_iterator_random_access);
  HS_RUN(test_iterator_comparisons);
  HS_RUN(test_iterator_after_wrap);
  HS_RUN(test_const_iterator);
  HS_RUN(test_iterator_arrow_operator);
  HS_RUN(test_cbegin_cend);
  HS_RUN(test_reverse_iteration);
  HS_RUN(test_reverse_iteration_after_wrap);

  HS_RUN(test_empty_matches_is_empty);
  HS_RUN(test_max_size_is_capacity);
  HS_RUN(test_swap_exchanges_contents);
  HS_RUN(test_swap_after_wrap);
  HS_RUN(test_deleted_address_of);
  HS_RUN(test_nontrivial_swap_after_wrap_and_adl);
  HS_RUN(test_equality_compares_live_run);

  HS_RUN(test_index_assignment);

  HS_RUN(test_for_each_visits_front_to_back);
  HS_RUN(test_for_each_after_wrap_matches_indexing);
  HS_RUN(test_for_each_empty_and_const);
  HS_RUN(test_is_linear_tracks_head);

  return fixture.result();
}

} // namespace scb_tests
} // namespace hs_test
