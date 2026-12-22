/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file excitable_field.h
 * @brief Diffusing scalar fields and excitable waves on the reaction graph.
 */

#include "core/spatial/reaction_graph.h"
#include <algorithm>
#include <cstdint>

namespace ReactionGraph {

/** @brief Fixed-point blend of a node and its neighborhood with uniform loss. */
class Diffusion {
public:
  /**
   * @param fraction Weight of the neighborhood mean in [0, 1].
   * @param evaporation Fraction lost per step in [0, 1].
   */
  Diffusion(float fraction, float evaporation) {
    HS_CHECK(hs::finite(fraction) && hs::finite(evaporation) && fraction >= 0 &&
                 fraction <= 1 && evaporation >= 0 && evaporation <= 1,
             "Diffusion fractions outside [0,1]");
    const auto RETAINED =
        static_cast<uint32_t>((1 - evaporation) * 65536 + 0.5f);
    surrounding = static_cast<uint32_t>(fraction * RETAINED + 0.5f);
    local = RETAINED - surrounding;
  }

  /**
   * @param center Current value.
   * @param sum Sum of the RD_K neighbor values.
   * @return Updated value rounded down after mixing the rounded mean.
   */
  uint16_t next(uint16_t center, uint32_t sum) const {
    const uint32_t MEAN = (sum + RD_K / 2) / RD_K;
    // The Q16 weights sum to at most 65536, so the sum fits in uint32_t.
    return static_cast<uint16_t>((center * local + MEAN * surrounding) >> 16);
  }

private:
  uint32_t local;       ///< Retained center weight.
  uint32_t surrounding; ///< Retained neighborhood weight.
};

/** @brief A firing front followed by a decaying pulse and a refractory period. */
class Excitation {
public:
  static constexpr uint8_t PULSE_TICKS = 10; ///< Steps of visible decay.
  static constexpr uint8_t MAX_REFRACTORY =
      UINT8_MAX - PULSE_TICKS; ///< Longest recovery.

  /**
   * @param firing_ticks Conducting steps at the start of a pulse, 1..PULSE_TICKS.
   * @param refractory_ticks Inactive steps after decay, 0..MAX_REFRACTORY.
   */
  Excitation(uint8_t firing_ticks, uint8_t refractory_ticks)
      : firing_floor(UINT8_MAX - firing_ticks), recovery(refractory_ticks) {
    HS_CHECK(firing_ticks > 0 && firing_ticks <= PULSE_TICKS &&
                 refractory_ticks <= MAX_REFRACTORY,
             "Excitation interval outside byte encoding");
  }

  /** @param state Encoded cell state.
   * @return Whether the cell stimulates neighbors. */
  bool firing(uint8_t state) const { return state > firing_floor; }

  /** @param state Encoded cell state.
   * @return Pulse amplitude in [0, 1], zero during recovery or rest. */
  static float pulse(uint8_t state) {
    return std::max(0, state - MAX_REFRACTORY) * (1.0f / PULSE_TICKS);
  }

  /** @param state Current encoded cell state, zero at rest.
   * @param stimulus Whether a resting cell should fire.
   * @return State one tick later. Recovery duration is latched at pulse end. */
  uint8_t next(uint8_t state, bool stimulus) const {
    if (state == 0)
      return stimulus ? UINT8_MAX : 0;
    return state == MAX_REFRACTORY + 1 ? recovery : state - 1;
  }

private:
  uint8_t firing_floor; ///< Exclusive lower bound for propagating states.
  uint8_t recovery;     ///< Recovery duration after each pulse.
};

/** @brief Synchronous propagation through a diffusing, thresholded medium. */
class ExcitableField {
  /** @brief Values at one time on the entire lattice. */
  struct Frame {
    uint16_t density[RD_N];   ///< Conductive material.
    uint8_t excitation[RD_N]; ///< Pulse and recovery state.
  };
  Frame *current = nullptr; ///< Source of samples and destination of deposits.
  static constexpr int DELAY = 256;
  static_assert(DELAY <= RD_N);

public:
  static constexpr size_t BYTES = sizeof(Frame); ///< Persistent lattice bytes.
  /// Bytes `step()` borrows from `scratch_arena_a` for delayed writes.
  static constexpr size_t SCRATCH_BYTES =
      DELAY * (sizeof(uint16_t) + sizeof(uint8_t));

  /** @brief Validates the lattice and starts at rest with zero density.
   * @param arena Storage for the live lattice. */
  HS_FLASH_MEMBER void init(Arena &arena) {
    validate_neighbor_runs();
    for (unsigned r = 0; r < NEIGHBOR_RUN_COUNT; ++r)
      for (int delta : neighbor_runs[r].delta)
        // no death case: the offsets come from the generated lattice.
        HS_CHECK(delta >= -DELAY, "excitable field write delay too short");
    current = arena.make<Frame>();
  }

  /** @param node Lattice index in [0, RD_N).
   * @return Current density in deposit units. */
  uint16_t density(int node) const {
    HS_AUDIT_CHECK(node >= 0 && node < RD_N, "density index outside lattice");
    return current->density[node];
  }

  /** @param node Lattice index in [0, RD_N).
   * @return Current encoded excitation, zero at rest. */
  uint8_t excitation(int node) const {
    HS_AUDIT_CHECK(node >= 0 && node < RD_N,
                   "excitation index outside lattice");
    return current->excitation[node];
  }

  /** @brief Adds to the current density with saturation.
   * @param node Lattice index in [0, RD_N).
   * @param amount Material to add.
   * @param cap Upper bound on the resulting density. */
  void deposit(int node, uint16_t amount, uint16_t cap) {
    HS_AUDIT_CHECK(node >= 0 && node < RD_N, "deposit index outside lattice");
    auto &value = current->density[node];
    value = static_cast<uint16_t>(std::min<int>(value + amount, cap));
  }

  /** @brief Evolves both fields from the same pre-step snapshot.
   * @tparam Spark Callable deciding spontaneous stimulation at a node.
   * @param diffusion Scalar mixing and evaporation.
   * @param wave Propagation and recovery intervals.
   * @param threshold Exclusive minimum density to start a pulse.
   * @param spark Called in node order only for conductive resting nodes
   * without a firing neighbor. Must not access this field during the sweep. */
  template <typename Spark>
  HS_HOT_FLASH_MEMBER void step(Diffusion diffusion, Excitation wave,
                                uint16_t threshold, Spark &&spark) {
    ScratchScope scope(scratch_arena_a);
    auto *levels = scratch_arena_a.allocate_n<uint16_t>(DELAY);
    auto *states = scratch_arena_a.allocate_n<uint8_t>(DELAY);
    auto commit = [&](int node) {
      current->density[node] = levels[node % DELAY];
      current->excitation[node] = states[node % DELAY];
    };
    int i = 0;
    for (unsigned r = 0; r < NEIGHBOR_RUN_COUNT; ++r) {
      const auto &run = neighbor_runs[r];
      for (; i < run.end; ++i) {
        uint32_t sum = 0;
        uint8_t peak = 0;
        for (int delta : run.delta) {
          sum += current->density[i + delta];
          peak = std::max(peak, current->excitation[i + delta]);
        }
        const auto LEVEL = current->density[i];
        const auto STATE = current->excitation[i];
        const bool STIMULUS =
            !STATE && LEVEL > threshold && (wave.firing(peak) || spark(i));
        // After this node's reads, no future edge can reach i - DELAY.
        if (i >= DELAY)
          commit(i - DELAY);
        levels[i % DELAY] = diffusion.next(LEVEL, sum);
        states[i % DELAY] = wave.next(STATE, STIMULUS);
      }
    }
    for (int node = RD_N - DELAY; node < RD_N; ++node)
      commit(node);
  }
};

} // namespace ReactionGraph
