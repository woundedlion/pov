/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file event_queue.h
 * @brief Arena-backed priority queue for branch growth events.
 */

#include <cstddef>
#include <cstdint>
#include <utility>

#include "core/animation/branch_growth/layout.h"
#include "core/memory.h"
#include "core/platform/attributes.h"

namespace Animation::detail {

/** @brief Fixed-capacity min-heap ordered by BranchEvent::precedes. */
class BranchEventQueue {
public:
  /**
   * @brief Allocates storage for the lifetime of the simulation.
   * @param arena Persistent storage.
   * @param capacity Maximum number of scheduled events.
   */
  void bind(Arena &arena, size_t capacity) {
    events.bind(arena, capacity);
    for (size_t i = 0; i < capacity; ++i)
      events.emplace_back();
    clear();
  }

  /** @brief Discards all pending events. */
  void clear() { count = 0u; }

  /** @return Whether all event slots are occupied. */
  bool full() const { return count == events.size(); }

  /**
   * @param time_q8 Inclusive time limit in Q8 ticks.
   * @return Whether the earliest event is due.
   */
  bool due(uint32_t time_q8) const {
    return count > 0u && events[0].time_q8 <= time_q8;
  }

  /**
   * @param kind Event kind to match.
   * @param others Additional event kinds to match.
   * @tparam Kinds Additional BranchEventKind argument types.
   * @return Whether any matching event is pending.
   */
  template <typename... Kinds>
  bool contains(BranchEventKind kind, Kinds... others) const {
    for (uint32_t i = 0; i < count; ++i) {
      const auto k = events[i].kind;
      if (k == kind || ((k == others) || ...))
        return true;
    }
    return false;
  }

  /**
   * @brief Rebases pending timestamps in place.
   * @tparam Rebase Clock adjustment preserving event order.
   * @param adjust Updates one Q8 timestamp.
   */
  template <typename Rebase> void rebase(Rebase adjust) {
    for (uint32_t i = 0; i < count; ++i)
      adjust(events[i].time_q8);
  }

  /**
   * @param ev Event to schedule.
   * @return False when full.
   */
  HS_FLASH_MEMBER bool push(const BranchEvent &ev) {
    if (full())
      return false;
    uint32_t i = count++;
    while (i > 0u) {
      const uint32_t p = (i - 1u) >> 1u;
      if (!ev.precedes(events[p]))
        break;
      events[i] = events[p];
      i = p;
    }
    events[i] = ev;
    return true;
  }

  /** @return Earliest pending event. Requires a nonempty queue. */
  HS_FLASH_MEMBER BranchEvent pop() {
    const BranchEvent top = events[0];
    events[0] = events[--count];
    uint32_t i = 0u;
    while (true) {
      const uint32_t l = 2u * i + 1u;
      const uint32_t r = l + 1u;
      uint32_t best = i;
      if (l < count && events[l].precedes(events[best]))
        best = l;
      if (r < count && events[r].precedes(events[best]))
        best = r;
      if (best == i)
        break;
      std::swap(events[i], events[best]);
      i = best;
    }
    return top;
  }

private:
  ArenaVector<BranchEvent> events;
  uint32_t count = 0u;
};

} // namespace Animation::detail
