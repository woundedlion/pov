/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/// @file
/// Host-only compact instruction-cache replay and optimal replacement.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <memory>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if defined(_WIN32)
/// Python host library export.
#define LAYOUT_API extern "C" __declspec(dllexport)
#else
/// Python host library export.
#define LAYOUT_API extern "C"
#endif

namespace {
constexpr size_t SETS = 512;            ///< Physical instruction cache sets.
constexpr uint64_t EMPTY = UINT64_MAX;  ///< Unoccupied way.
constexpr uint64_t FOREIGN = EMPTY - 1; ///< Unreachable adversarial tag.
constexpr uint32_t SKIP = UINT32_MAX;   ///< Non-flash selector.
constexpr unsigned PROMOTE = 1;         ///< Refresh victim order on hits.
constexpr unsigned ADVERSE = 2;         ///< Seed adversarial tags.
constexpr unsigned LOCALITY = 4;        ///< Measure span crossings and jumps.
constexpr unsigned COMPARE = 8;         ///< Also count adversarial misses.

/// Two tags in eviction order, with reserved tags outside the physical line range.
struct Bucket {
  uint64_t older = EMPTY; ///< Next victim.
  uint64_t newer = EMPTY; ///< Retained tag.

  /// Update the two-way replacement state.
  /// @param line Physical cache line.
  /// @param flags Hit and seeding policy bits.
  /// @return Whether the access requires a refill.
  bool miss(uint64_t line, unsigned flags) {
    if (newer == line)
      return false;
    if (older == line) {
      if (flags & PROMOTE)
        std::swap(older, newer);
      return false;
    }
    if ((flags & ADVERSE) && newer == EMPTY) {
      older = line;
      newer = FOREIGN;
      if (flags & PROMOTE)
        std::swap(older, newer);
      return false;
    }
    older = newer;
    newer = line;
    return true;
  }
};

/// Aggregate counts and the first-touch histogram, mirrored by the Python binding.
struct Counts {
  uint64_t accesses = 0;       ///< Measured flash line visits.
  uint64_t crossings = 0;      ///< Within-run line boundaries.
  uint64_t distance = 0;       ///< Absolute line distance between runs.
  uint64_t misses = 0;         ///< Measured refills.
  uint64_t sequential = 0;     ///< Adjacent forward refills.
  uint64_t alt_misses = 0;     ///< Adversarial refills.
  uint64_t alt_sequential = 0; ///< Adversarial adjacent forward refills.
  uint64_t touches[SETS]{};    ///< Distinct measured lines per set.
};

/// Ordered (step, line) pairs for one batch, released by layout_release.
using Output = std::vector<uint64_t>;

/// Simulate one packed placement over a compact byte stream.
/// @param runs Selector, offset, length and repeat tuples.
/// @param count Number of tuples.
/// @param bases Selector addresses.
/// @param selectors Number of addresses.
/// @param flags Policy and diagnostic bits.
/// @param warm Incoming physical cache lines.
/// @param n_warm Warmup length.
/// @param[out] stats Placement counters.
/// @param[in,out] output Batch refill log.
/// @return False for invalid runs or an unrepresentable access key.
bool replay(const uint32_t *runs, size_t count, const uint32_t *bases,
            size_t selectors, unsigned flags, const uint32_t *warm,
            size_t n_warm, Counts &stats, Output &output) {
  std::array<Bucket, SETS> cache, alternate;
  for (size_t i = 0; i < n_warm; ++i)
    cache[warm[i] % SETS].miss(warm[i], flags);
  std::unordered_set<uint64_t> seen;
  uint64_t step = 0;
  uint64_t previous = EMPTY;
  uint64_t next_line = EMPTY;
  uint64_t alt_next = EMPTY;
  for (size_t i = 0; i < count; ++i) {
    const uint32_t *run = runs + i * 4;
    uint64_t repeat = run[3];
    if (run[0] >= selectors || !run[2] || !repeat ||
        step + repeat > (UINT64_C(1) << 48))
      return false;
    uint64_t base = bases[run[0]];
    if (base != SKIP) {
      uint64_t first = (base + run[1]) >> 5;
      uint64_t last = (base + run[1] + run[2] - 1) >> 5;
      uint64_t span = last - first;
      if (span >= 65536)
        return false;
      stats.accesses += (span + 1) * repeat;
      if (flags & LOCALITY) {
        stats.crossings += span * repeat;
        stats.distance += span * (repeat - 1);
        if (previous != EMPTY)
          stats.distance +=
              std::max(first, previous) - std::min(first, previous);
        previous = last;
      }
      // A run with at most one line per set remains resident across repeats.
      uint64_t passes = span < SETS ? 1 : repeat;
      for (uint64_t r = 0; r < passes; ++r) {
        for (uint64_t line = first; line <= last; ++line) {
          size_t s = line % SETS;
          if (r == 0 && seen.insert(line).second)
            ++stats.touches[s];
          if (cache[s].miss(line, flags)) {
            ++stats.misses;
            stats.sequential += line == next_line;
            next_line = line + 1;
            output.push_back(((step + r) << 16) + (line - first));
            output.push_back(line);
          }
          if ((flags & COMPARE) && alternate[s].miss(line, flags | ADVERSE)) {
            ++stats.alt_misses;
            stats.alt_sequential += line == alt_next;
            alt_next = line + 1;
          }
        }
      }
    }
    step += repeat;
  }
  return true;
}
} // namespace

/// Binding version for the layout_native shared library.
/// @return ABI revision.
LAYOUT_API unsigned layout_abi() { return 1; }

/// Replay a batch, returning an opaque owner for the ordered event buffer.
/// @param runs Compact byte tuples.
/// @param count Number of tuples.
/// @param bases Row-major selector addresses by placement.
/// @param selectors Number of addresses per placement.
/// @param batch Number of placements.
/// @param flags Policy and diagnostic bits.
/// @param warm Incoming physical cache lines.
/// @param n_warm Warmup length.
/// @param[out] stats Zero-initialized counters per placement.
/// @param[out] events Alternating access keys and lines in placement order.
/// @param[out] owner Allocation handle.
/// @return Zero on success, positive for invalid input or negative on allocation failure.
LAYOUT_API int layout_batch(const uint32_t *runs, size_t count,
                            const uint32_t *bases, size_t selectors,
                            size_t batch, unsigned flags, const uint32_t *warm,
                            size_t n_warm, Counts *stats,
                            const uint64_t **events, void **owner) noexcept {
  try {
    auto output = std::make_unique<Output>();
    for (size_t b = 0; b < batch; ++b)
      if (!replay(runs, count, bases + b * selectors, selectors, flags, warm,
                  n_warm, stats[b], *output))
        return 1;
    *events = output->data();
    *owner = output.release();
    return 0;
  } catch (...) {
    return -1;
  }
}

/// Release a successful layout_batch result.
/// @param owner Allocation handle.
LAYOUT_API void layout_release(void *owner) noexcept {
  delete static_cast<Output *>(owner);
}

/// Filter one set's events in place and return its first touches and misses.
/// @param[in,out] events Alternating access keys and lines.
/// @param count Number of events.
/// @param flags Policy bits.
/// @param warm Incoming lines in this set.
/// @param n_warm Warmup length.
/// @param[out] counts Distinct lines and refills.
/// @return Zero on success or negative on allocation failure.
LAYOUT_API int layout_set(uint64_t *events, size_t count, unsigned flags,
                          const uint32_t *warm, size_t n_warm,
                          uint64_t *counts) noexcept {
  try {
    Bucket cache;
    for (size_t i = 0; i < n_warm; ++i)
      cache.miss(warm[i], flags);
    std::unordered_set<uint64_t> seen;
    size_t misses = 0;
    for (size_t i = 0; i < count; ++i) {
      uint64_t line = events[i * 2 + 1];
      seen.insert(line);
      if (cache.miss(line, flags)) {
        events[misses * 2] = events[i * 2];
        events[misses * 2 + 1] = line;
        ++misses;
      }
    }
    counts[0] = seen.size();
    counts[1] = misses;
    return 0;
  } catch (...) {
    return -1;
  }
}

/// Mark measured Belady hits after a warm prefix of the same physical stream.
/// @param lines Incoming and measured lines.
/// @param count Total number of lines.
/// @param prefix Warmup length.
/// @param capacity Fully associative cache capacity in lines.
/// @param[out] hits Hit bit per measured byte-stream access.
/// @return Zero on success or negative on allocation failure.
LAYOUT_API int layout_belady(const uint32_t *lines, size_t count, size_t prefix,
                             size_t capacity, uint8_t *hits) noexcept {
  try {
    std::vector<size_t> next(count);
    std::unordered_map<uint32_t, size_t> future;
    for (size_t i = count; i-- > 0;) {
      auto found = future.emplace(lines[i], i);
      next[i] = found.second ? count + i : found.first->second;
      found.first->second = i;
    }
    // Each resident has a distinct next access or a unique terminal position.
    std::set<size_t> residents;
    for (size_t i = 0; i < count; ++i) {
      bool hit = residents.erase(i) != 0;
      if (i >= prefix)
        hits[i - prefix] = hit;
      if (!capacity)
        continue;
      if (residents.size() == capacity)
        residents.erase(std::prev(residents.end()));
      residents.insert(next[i]);
    }
    return 0;
  } catch (...) {
    return -1;
  }
}
