/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief POV sync acceptance, acquisition, and master emission.
 */

#include <initializer_list>

#include "tests/pov_sync/context.h"

namespace hs_test::pov_sync_tests {

// ── Acceptance gate + acquisition states (§5.3) ─────────────────────────────

/**
 * @brief Verifies the snap acceptance gate and ACQUIRE/LOCKED transitions:
 *        small corrections pass, an implied W/2 correction fails,
 *        `reject_fallback` consecutive rejections trigger ACQUIRE,
 *        and a hard snap relocks.
 * @details Exercised for both a forged boundary and a fully corrupted
 *          timebase.
 */
inline void test_snap_gate() {
  const Config cfg = test_config();

  Config exact = cfg;
  exact.cycles_per_half_rev = COL * (exact.W / 2);
  const uint32_t period = exact.cycles_per_half_rev;
  auto burst = [&](Symbol symbol, uint32_t t) {
    const uint32_t count = symbol_pulse_count(symbol);
    return BurstSnapshot{count, t,
                         t + (count - 1) * exact.pulse_pitch_cycles()};
  };
  for (Symbol symbol : {Symbol::HALF, Symbol::ZERO}) {
    const uint32_t instant = symbol == Symbol::HALF ? period : 2 * period;
    const Symbol next = symbol == Symbol::HALF ? Symbol::ZERO : Symbol::HALF;
    const BurstSnapshot follow_up = burst(next, instant + period);
    for (int sign : {-1, 1}) {
      for (int offset : {-1, 0, 1, static_cast<int>(COL / 2)}) {
        SyncBoard board(exact);
        board.seed(0u, false);
        flywheel_mut(board).force_lock();
        const uint32_t t =
            instant + sign * (exact.gate_cols * static_cast<int>(COL) + offset);
        const BurstSnapshot probe = burst(symbol, t);
        board.tick(probe.last_cycles + exact.gap_timeout_cycles(), &probe);
        const uint32_t accepted = offset <= 0 ? 1u : 0u;
        HS_EXPECT_EQ(board.telemetry_snapshot().symbols_accepted, accepted);
        HS_EXPECT_EQ(board.telemetry_snapshot().symbols_rejected_gate, 0u);
        board.tick(follow_up.last_cycles + exact.gap_timeout_cycles(),
                   &follow_up);
        HS_EXPECT_EQ(board.telemetry_snapshot().symbols_accepted,
                     accepted + 1u);
      }
    }
  }

  // Forged boundary on a LOCKED flywheel.
  {
    Flywheel f(cfg);
    f.seed(1000000u);
    f.force_lock();
    // True HALF arrives 2 columns "early" by local reckoning: accept.
    HS_EXPECT_EQ(f.snap(Boundary::HALF, 1000000u + PERIOD - 2 * COL),
                 Flywheel::SnapOutcome::ACCEPTED);
    HS_EXPECT_EQ(f.position(1000000u + PERIOD - 2 * COL), 144);

    // Forged ZERO at HALF triggers ACQUIRE after `reject_fallback` rejections.
    uint32_t t = 1000000u + PERIOD - 2 * COL;
    Flywheel::SnapOutcome last = Flywheel::SnapOutcome::ACCEPTED;
    for (int i = 0; i < cfg.reject_fallback; ++i) {
      t += 10 * COL;
      last = f.snap(Boundary::ZERO, t);
    }
    HS_EXPECT_EQ(last, Flywheel::SnapOutcome::REJECTED_FELL_BACK);
    HS_EXPECT_EQ(f.lock(), LockState::ACQUIRE);
    // ACQUIRE: hard snap, relocks.
    t += 10 * COL;
    HS_EXPECT_EQ(f.snap(Boundary::ZERO, t), Flywheel::SnapOutcome::ACCEPTED);
    HS_EXPECT_EQ(f.lock(), LockState::LOCKED);
    HS_EXPECT_EQ(f.position(t), 0);
  }

  // A corrupted timebase triggers ACQUIRE after `reject_fallback` good
  // symbols are rejected (spec §12).
  {
    Flywheel f(cfg);
    // Corrupt: hard-snap to a bogus mid-rev edge (simulates a forged burst
    // accepted during ACQUIRE).
    f.seed(1000000u);
    f.snap(Boundary::HALF, 1000000u + 72 * COL); // W/4 off
    f.force_lock();
    // Real boundary stream: ZERO at k·rev, HALF at k·rev + half.
    uint32_t t = 1000000u + PERIOD; // true HALF instant
    Boundary b = Boundary::HALF;
    int accepted_at = -1;
    for (int i = 0; i < cfg.reject_fallback + 1; ++i) {
      if (f.snap(b, t) == Flywheel::SnapOutcome::ACCEPTED) {
        accepted_at = i;
        break;
      }
      t += PERIOD;
      b = opposite(b);
    }
    // The first symbol after `reject_fallback` rejections snaps.
    HS_EXPECT_EQ(accepted_at, cfg.reject_fallback);
    HS_EXPECT_EQ(f.lock(), LockState::LOCKED);
    HS_EXPECT_EQ(f.position(t), boundary_column(b, 288));
  }
}

/**
 * @brief Verifies the suspect-burst timeout counts a gate rejection only while
 *        LOCKED.
 */
inline void test_suspect_timeout_acquire_uncounted() {
  const Config cfg = test_config();
  const uint32_t col = cfg.cycles_per_column();
  SyncBoard board(cfg);
  board.seed(1000u, /*is_master=*/false);
  flywheel_mut(board).force_lock();

  // An isolated valid-count burst at column 40 — far from both boundaries — is
  // held as a suspect awaiting a beacon train.
  const uint32_t head = 1000u + 40u * col;
  const BurstSnapshot suspect{1, head, head};
  board.tick(head + 5 * col, &suspect);
  const uint32_t rejected = board.telemetry_snapshot().symbols_rejected_gate;

  // Fall back to ACQUIRE before the suspect times out.
  for (int i = 0; i < cfg.reject_fallback; ++i)
    flywheel_mut(board).note_rejection();
  HS_EXPECT_EQ(lock(board), LockState::ACQUIRE);
  board.tick(head + 40 * col, nullptr); // past the interdigit window
  HS_EXPECT_EQ(board.telemetry_snapshot().symbols_rejected_gate, rejected);
}

/** @brief Isolated noise costs at most one fallback strike per half-revolution. */
inline void test_isolated_noise_preserves_recent_boundary_lock() {
  const Config cfg = test_config();
  const uint32_t col = cfg.cycles_per_column();
  SyncBoard board(cfg);
  board.seed(1000u, false);
  flywheel_mut(board).force_lock();
  constexpr uint32_t COLUMNS[] = {30u, 60u, 90u, 120u};
  HS_EXPECT_GE(static_cast<int32_t>(std::size(COLUMNS)), cfg.reject_fallback);
  for (uint32_t column : COLUMNS) {
    const uint32_t head = 1000u + column * col;
    const BurstSnapshot noise{1, head, head};
    board.tick(head + 5u * col, &noise);
    board.tick(head + 26u * col, nullptr);
    HS_EXPECT_EQ(lock(board), LockState::LOCKED);
  }
  HS_EXPECT_EQ(board.telemetry_snapshot().symbols_rejected_gate,
               std::size(COLUMNS));
}

/**
 * @brief ACQUIRE requires quiet before and after a valid boundary burst.
 */
inline void test_acquire_isolation_guard() {
  const Config cfg = test_config();
  const uint32_t col = cfg.cycles_per_column();
  const uint32_t head = 1000u + 40u * col;
  const BurstSnapshot digit0{2, head, head + col};

  SyncBoard board(cfg);
  board.seed(1000u, /*is_master=*/false);
  HS_EXPECT_EQ(lock(board), LockState::ACQUIRE);
  board.tick(head + col + static_cast<uint32_t>(cfg.gap_timeout_cols) * col,
             &digit0);
  // The beacon's next digit.
  const uint32_t d1 =
      head + col + static_cast<uint32_t>(cfg.gap_timeout_cols + 1) * col;
  const BurstSnapshot digit1{1, d1, d1};
  board.tick(d1 + static_cast<uint32_t>(cfg.gap_timeout_cols) * col, &digit1);
  board.tick(d1 + cfg.acquire_quiet_cycles(), nullptr);
  HS_EXPECT_EQ(lock(board), LockState::ACQUIRE);
  HS_EXPECT_EQ(board.telemetry_snapshot().symbols_accepted, 0u);
  HS_EXPECT_EQ(board.telemetry_snapshot().lock_transitions, 0u);

  SyncBoard quiet(cfg);
  quiet.seed(1000u, /*is_master=*/false);
  quiet.tick(head + col + static_cast<uint32_t>(cfg.gap_timeout_cols) * col,
             &digit0);
  const uint32_t iso = head + col + cfg.acquire_quiet_cycles();
  const BurstSnapshot isolated{1, iso, iso};
  quiet.tick(iso + cfg.gap_timeout_cycles(), &isolated);
  HS_EXPECT_EQ(lock(quiet), LockState::ACQUIRE);
  quiet.tick(iso + cfg.acquire_quiet_cycles() - 1u, nullptr);
  HS_EXPECT_EQ(lock(quiet), LockState::ACQUIRE);
  quiet.tick(iso + cfg.acquire_quiet_cycles(), nullptr);
  HS_EXPECT_EQ(lock(quiet), LockState::LOCKED);
  HS_EXPECT_EQ(quiet.telemetry_snapshot().symbols_accepted, 1u);
  HS_EXPECT_EQ(flywheel(quiet).position(iso), cfg.W / 2);

  // Boot itself observed no quiet, so the guard measures against the seed
  // instant: a valid-count burst inside that first window is beacon data.
  SyncBoard booted(cfg);
  booted.seed(1000u, /*is_master=*/false);
  const uint32_t early = 1000u + cfg.acquire_quiet_cycles() / 2u;
  const BurstSnapshot interior{1, early, early};
  booted.tick(early + static_cast<uint32_t>(cfg.gap_timeout_cols) * col,
              &interior);
  booted.tick(early + cfg.acquire_quiet_cycles(), nullptr);
  HS_EXPECT_EQ(lock(booted), LockState::ACQUIRE);
  HS_EXPECT_EQ(booted.telemetry_snapshot().symbols_accepted, 0u);
}

/** @brief An unfinished beacon digit blocks an ACQUIRE snap. */
inline void test_acquire_waits_for_late_beacon_digit() {
  const Config cfg = test_config(48);
  const uint32_t col = cfg.cycles_per_column();
  const uint32_t first = 1000u + 40u * col;
  const uint32_t second = first + (cfg.gap_timeout_cols + 1) * col + col / 16;
  SyncBoard board(cfg);
  board.seed(1000u, /*is_master=*/false);
  BurstSnapshot burst;
  board.on_sync_edge(first);
  HS_EXPECT_TRUE(
      board.claim_sync_burst(first + cfg.gap_timeout_cycles(), &burst));
  board.tick(first + cfg.gap_timeout_cycles(), &burst);

  for (uint32_t pulse = 0; pulse < 8; ++pulse)
    board.on_sync_edge(second + pulse * cfg.beacon_pitch_cols * col);
  const uint32_t expiration = first + cfg.acquire_quiet_cycles();
  HS_EXPECT_FALSE(board.claim_sync_burst(expiration, &burst));
  board.tick(expiration, nullptr);
  HS_EXPECT_EQ(lock(board), LockState::ACQUIRE);

  const uint32_t complete =
      second + 7 * cfg.beacon_pitch_cols * col + cfg.gap_timeout_cycles();
  HS_EXPECT_TRUE(board.claim_sync_burst(complete, &burst));
  board.tick(complete, &burst);
  HS_EXPECT_EQ(board.telemetry_snapshot().symbols_accepted, 0u);
}

/**
 * @brief A board in ACQUIRE learns content identity from a complete beacon.
 * @details The beacon head for effect 9 has two pulses, so its count cannot
 * represent a boundary symbol.
 */
inline void test_acquire_beacon_train_joins() {
  const Config cfg = test_config(16);
  const uint32_t col = cfg.cycles_per_column();
  SyncBoard board(cfg);
  board.seed(1000u, /*is_master=*/false);
  HS_EXPECT_EQ(lock(board), LockState::ACQUIRE);
  HS_EXPECT_FALSE(content(board).identity_known);

  // A full train from column 40 on.
  uint8_t d[BEACON_DIGITS];
  encode_beacon_digits(9, 5, d);
  HS_EXPECT_EQ(static_cast<int>(d[0]) + 1, 2); // head: no valid symbol count
  uint32_t f = feed_beacon_train(board, cfg, 1000u + 40u * col, d);
  HS_EXPECT_FALSE(content(board).identity_known);
  HS_EXPECT_EQ(board.build_word(), 0u);
  SyncBoard noisy(cfg);
  noisy.seed(1000u, false);
  feed_beacon_train(noisy, cfg, 1000u + 40u * col, d);
  noisy.on_sync_edge(f);
  noisy.tick(f + cfg.acquire_quiet_cycles(), nullptr);
  HS_EXPECT_EQ(noisy.build_word(), 0u);
  noisy.seed(f, false);
  noisy.tick(f + cfg.acquire_quiet_cycles(), nullptr);
  HS_EXPECT_FALSE(content(noisy).identity_known);

  board.tick(f + cfg.acquire_quiet_cycles(), nullptr);
  HS_EXPECT_EQ(board.telemetry_snapshot().beacons_ok, 1u);
  HS_EXPECT_EQ(board.telemetry_snapshot().beacons_rejected, 0u);
  HS_EXPECT_TRUE(content(board).identity_known);
  HS_EXPECT_EQ(content(board).effect_index, 9);
  HS_EXPECT_EQ(content(board).rev_in_effect, 5u);
  // The head reached the symbol path too, and was discarded there on its count.
  HS_EXPECT_EQ(board.telemetry_snapshot().symbols_discarded_invalid, 1u);
  HS_EXPECT_EQ(board.telemetry_snapshot().symbols_accepted, 0u);
  HS_EXPECT_EQ(lock(board), LockState::ACQUIRE);

  // The next isolated boundary locks after the trailing quiet window.
  const uint32_t z = f + cfg.acquire_quiet_cycles();
  const uint32_t zspan = 2u * static_cast<uint32_t>(cfg.pulse_pitch_cols) * col;
  const BurstSnapshot zero{3, z, z + zspan};
  board.tick(z + zspan + cfg.gap_timeout_cycles(), &zero);
  HS_EXPECT_EQ(lock(board), LockState::ACQUIRE);
  board.tick(z + zspan + cfg.acquire_quiet_cycles(), nullptr);
  HS_EXPECT_EQ(lock(board), LockState::LOCKED);
  HS_EXPECT_EQ(board.telemetry_snapshot().symbols_accepted, 1u);
  HS_EXPECT_EQ(flywheel(board).position(z), 0);
  HS_EXPECT_EQ(content(board).effect_index, 9);
  HS_EXPECT_EQ(board.telemetry_snapshot().beacons_ok, 1u);
}

// ── Master emission self-censor (§5.2) ──────────────────────────────────────

/** @brief On-time boundary bursts retain their oversampled two-column pitch. */
inline void test_emitter_on_time_pitch() {
  const Config cfg = test_config();
  bool aborted = false;
  // Tick on an eighth-column grid.
  SymbolEmitter e;
  const uint32_t B = 1000000u;
  HS_EXPECT_TRUE(e.schedule_boundary(Symbol::ZERO, B, B + COL / 8, cfg));
  HS_EXPECT_FALSE(e.schedule_boundary(Symbol::HALF, B, B, cfg));
  std::vector<uint32_t> pulses;
  for (uint32_t t = B + COL / 8; t < B + 8 * COL; t += COL / 8) {
    if (e.tick(t, cfg, &aborted))
      pulses.push_back(t);
    HS_EXPECT_FALSE(aborted);
  }
  HS_EXPECT_EQ(pulses.size(), static_cast<size_t>(3));
  if (pulses.size() == 3) {
    HS_EXPECT_LE(pulses[0] - B, COL / 8);
    HS_EXPECT_LE(pulses[1] - (B + 2 * COL), COL / 8);
    HS_EXPECT_LE(pulses[2] - (B + 4 * COL), COL / 8);
  }
}

/** @brief Late boundaries are censored and future boundaries wait until due. */
inline void test_emitter_boundary_censoring() {
  const Config cfg = test_config();
  bool aborted = false;
  // Late past the censor budget: the whole symbol is censored.
  {
    SymbolEmitter e;
    HS_EXPECT_FALSE(e.schedule_boundary(
        Symbol::ZERO, 1000u, 1000u + cfg.late_censor_cycles() + 1, cfg));
  }

  // Boundary scheduled in the future (now before at_cycles) is not late: it is
  // accepted and emitted once `now` reaches the boundary.
  {
    SymbolEmitter e;
    const uint32_t AT = 1000000u;
    const uint32_t early = AT - 2u * cfg.late_censor_cycles(); // well before
    HS_EXPECT_TRUE(e.schedule_boundary(Symbol::ZERO, AT, early, cfg));
    HS_EXPECT_FALSE(e.tick(early, cfg, &aborted)); // not due yet, no pulse
    HS_EXPECT_FALSE(aborted);
    HS_EXPECT_TRUE(e.tick(AT, cfg, &aborted)); // first pulse at the boundary
    HS_EXPECT_FALSE(aborted);
  }
}

/** @brief A late burst is truncated to an invalid count within the gap timeout; past it the emitter sends nothing more. */
inline void test_emitter_mid_burst_abort() {
  const Config cfg = test_config();
  bool aborted = false;
  for (const Symbol symbol : {Symbol::ZERO, Symbol::ZERO_EPOCH}) {
    for (uint32_t sent = 1; sent < symbol_pulse_count(symbol); ++sent) {
      SymbolEmitter e;
      EdgeMailbox mailbox;
      const uint32_t START = 1000000u;
      HS_EXPECT_TRUE(e.schedule_boundary(symbol, START, START, cfg));
      for (uint32_t i = 0; i < sent; ++i) {
        const uint32_t now = START + i * cfg.pulse_pitch_cycles();
        HS_EXPECT_TRUE(e.tick(now, cfg, &aborted));
        mailbox.on_edge(now, cfg.glitch_filter_cycles);
      }
      const uint32_t late = START + sent * cfg.pulse_pitch_cycles() +
                            cfg.late_censor_cycles() + 1;
      if (e.tick(late, cfg, &aborted))
        mailbox.on_edge(late, cfg.glitch_filter_cycles);
      HS_EXPECT_TRUE(aborted);
      HS_EXPECT_TRUE(e.idle());
      BurstSnapshot burst{};
      HS_EXPECT_TRUE(mailbox.try_claim(late + cfg.gap_timeout_cycles(),
                                       cfg.gap_timeout_cycles(),
                                       cfg.max_burst_cycles(), &burst));
      HS_EXPECT_EQ(classify_count(burst.count), Symbol::INVALID);
    }
  }

  {
    SymbolEmitter e;
    const uint32_t START = 1000000u;
    HS_EXPECT_TRUE(e.schedule_boundary(Symbol::ZERO, START, START, cfg));
    HS_EXPECT_TRUE(e.tick(START, cfg, &aborted));
    HS_EXPECT_FALSE(
        e.tick(START + cfg.gap_timeout_cycles() + 1, cfg, &aborted));
    HS_EXPECT_TRUE(aborted);
    HS_EXPECT_TRUE(e.idle());
  }
}

/** @brief Dropping pending emissions reports boundary and beacon kinds. */
inline void test_emitter_drop_reporting() {
  const Config cfg = test_config();
  // Drop a stale burst before scheduling the boundary, reporting its kind.
  using Dropped = SymbolEmitter::DroppedBurst;
  {
    SymbolEmitter e;
    HS_EXPECT_EQ(e.drop_pending_emission(), Dropped::NONE); // idle
    uint8_t d[BEACON_DIGITS];
    encode_beacon_digits(3, 9, d);
    HS_EXPECT_TRUE(e.schedule_beacon(d, 2000000u, cfg));
    HS_EXPECT_FALSE(e.schedule_beacon(d, 2000000u, cfg));
    HS_EXPECT_FALSE(e.schedule_boundary(Symbol::HALF, 2000000u, 2000000u, cfg));
    HS_EXPECT_FALSE(e.idle());
    HS_EXPECT_EQ(e.drop_pending_emission(), Dropped::BEACON);
    HS_EXPECT_TRUE(e.idle());
    HS_EXPECT_TRUE(e.schedule_boundary(Symbol::HALF, 2000000u, 2000000u, cfg));

    // An undrained boundary symbol is not a beacon drop.
    HS_EXPECT_EQ(e.drop_pending_emission(), Dropped::BOUNDARY);
    HS_EXPECT_TRUE(e.idle());
  }

  // A drained-but-not-yet-retired beacon frame must not make the boundary symbol
  // that follows it look like a beacon drop.
  {
    SymbolEmitter e;
    uint8_t d[BEACON_DIGITS];
    encode_beacon_digits(3, 9, d);
    e.schedule_beacon(d, 2000000u, cfg);
    bool aborted = false;
    for (uint32_t t = 0; t < 4000u && !e.idle(); ++t)
      e.tick(2000000u + t * (COL / 4), cfg, &aborted);
    HS_EXPECT_TRUE(e.idle());
    HS_EXPECT_TRUE(e.schedule_boundary(Symbol::HALF, 3000000u, 3000000u, cfg));
    HS_EXPECT_EQ(e.drop_pending_emission(), Dropped::BOUNDARY);
  }
}

/** @brief Emitted beacon digits round-trip through mailbox and parser. */
inline void test_emitter_beacon_loopback() {
  const Config cfg = test_config();
  bool aborted = false;
  // Inter-burst gaps terminate digits.
  SymbolEmitter e;
  EdgeMailbox m;
  BurstSnapshot claimed{};
  BeaconParser p;
  uint8_t d[BEACON_DIGITS];
  encode_beacon_digits(13, 22, d);
  const uint32_t T0 = 5000000u;
  e.schedule_beacon(d, T0, cfg);
  BeaconFrame f{};
  bool got = false, rejected = false;
  for (uint32_t t = T0; t < T0 + 100 * COL; t += COL / 8) {
    if (e.tick(t, cfg, &aborted))
      m.on_edge(t, cfg.glitch_filter_cycles);
    if (m.try_claim(t, cfg.gap_timeout_cycles(), UINT32_MAX, &claimed)) {
      bool r = false;
      if (p.feed(claimed, cfg, &f, &r))
        got = true;
      rejected = rejected || r;
    }
  }
  HS_EXPECT_TRUE(got);
  HS_EXPECT_FALSE(rejected);
  HS_EXPECT_EQ(f.effect_index, 13);
  HS_EXPECT_EQ(f.rev_count, 22u);
}

/** @brief Each emission fault increments only its own master counter. */
inline void test_master_emission_loss_counters() {
  const Config cfg = test_config();
  constexpr uint32_t T = 1000000u;
  const uint32_t P = cfg.cycles_per_half_rev;
  const uint32_t PITCH = cfg.pulse_pitch_cycles();
  const uint32_t LATE = cfg.late_censor_cycles() + 1u;
  const auto check = [&](std::initializer_list<uint32_t> ticks,
                         uint32_t censored, uint32_t aborted, uint32_t boundary,
                         uint32_t beacon) {
    SyncBoard board(cfg);
    board.seed(T, true);
    for (uint32_t tick : ticks)
      board.tick(T + tick, nullptr);
    const auto counts = board.telemetry_snapshot();
    HS_EXPECT_EQ(counts.emit_censored, censored);
    HS_EXPECT_EQ(counts.emit_aborted, aborted);
    HS_EXPECT_EQ(counts.boundary_bursts_dropped, boundary);
    HS_EXPECT_EQ(counts.beacons_overrun_dropped, beacon);
  };
  check({P + LATE}, 1, 0, 0, 0);
  check({P, 2 * P, 2 * P + PITCH + LATE}, 0, 1, 0, 0);
  check({P, 2 * P, 3 * P}, 0, 0, 1, 0);
  check({P, 2 * P, 2 * P + PITCH, 2 * P + 2 * PITCH, 2 * P + P / 2, 3 * P}, 0,
        0, 0, 1);
}

/** @brief A busy beacon is counted once and retried after the pending boundary clears. */
inline void test_master_beacon_busy_retry() {
  const Config cfg = test_config();
  SyncBoard board(cfg);
  board.seed(0, true);
  content_mut(board).rev_in_effect = 1;

  const uint32_t BEACON_AT = PERIOD / 2;
  SymbolEmitter &emitter = SyncBoardTestAccess::emitter(board);
  HS_EXPECT_TRUE(
      emitter.schedule_boundary(Symbol::ZERO, BEACON_AT + COL, BEACON_AT, cfg));

  SyncBoardTestAccess::maybe_schedule_beacon(board, BEACON_AT);
  HS_EXPECT_EQ(board.telemetry_snapshot().beacons_busy_dropped, 1u);

  SyncBoardTestAccess::maybe_schedule_beacon(board, BEACON_AT);
  HS_EXPECT_EQ(board.telemetry_snapshot().beacons_busy_dropped, 1u);

  HS_EXPECT_EQ(emitter.drop_pending_emission(),
               SymbolEmitter::DroppedBurst::BOUNDARY);
  SyncBoardTestAccess::maybe_schedule_beacon(board, BEACON_AT);
  HS_EXPECT_EQ(board.telemetry_snapshot().beacons_busy_dropped, 1u);
  HS_EXPECT_EQ(emitter.drop_pending_emission(),
               SymbolEmitter::DroppedBurst::BEACON);

  SyncBoardTestAccess::maybe_schedule_beacon(board, BEACON_AT);
  HS_EXPECT_EQ(emitter.drop_pending_emission(),
               SymbolEmitter::DroppedBurst::NONE);
}

// ── Master beacon late-coast bound (§6.4) ───────────────────────────────────

/** @brief Seeds the master and drains the first revolution's ZERO burst.
 * @param master Board to seed and advance.
 * @param cfg Board timing configuration.
 * @return Cycle at the start of the first revolution after the seed. */
inline uint32_t start_beacon_rev(SyncBoard &master, const Config &cfg) {
  constexpr uint32_t START = 1000000u;
  master.seed(START, true);
  const uint32_t epoch = START + 2u * cfg.cycles_per_half_rev;
  master.tick(epoch, nullptr);
  for (uint32_t pulse = 1; pulse < symbol_pulse_count(Symbol::ZERO); ++pulse)
    master.tick(epoch + pulse * cfg.pulse_pitch_cycles(), nullptr);
  return epoch;
}

/**
 * @brief Verifies a late beacon is censored before its tail can overrun HALF.
 * @details The last admissible start emits fully before HALF; one column later
 *          is censored.
 */
inline void test_beacon_late_coast() {
  const Config cfg = test_config();
  const uint32_t period = cfg.cycles_per_half_rev;

  uint32_t late_dropped = 0;
  struct PulseCounts {
    uint32_t beacon = 0;
    uint32_t half = 0;
  };
  // Resume the master's first post-ZERO tick of the beacon-due revolution at
  // `resume_col` plus `sub_col` cycles, then tick on column boundaries; count
  // beacon and HALF boundary pulses.
  auto run = [&](int32_t resume_col, uint32_t sub_col = 0) -> PulseCounts {
    SyncBoard m(cfg);
    const uint32_t epoch1 = start_beacon_rev(m, cfg);

    PulseCounts pulses;
    for (int32_t c = resume_col; c <= 150; ++c) {
      // Truncated cycles_per_column() falls before column c; position() floors
      // that instant to c-1, so use the rounded-up rational instant.
      const uint32_t at =
          epoch1 +
          static_cast<uint32_t>((static_cast<uint64_t>(c) * period + 143u) /
                                144u) +
          (c == resume_col ? sub_col : 0u);
      const TickActions a = m.tick(at, nullptr);
      if (a.pulse && c >= cfg.W / 4 && c < cfg.W / 2)
        ++pulses.beacon;
      if (a.pulse && c >= cfg.W / 2 && c < cfg.W / 2 + 4)
        ++pulses.half;
    }
    late_dropped = m.telemetry_snapshot().beacons_late_dropped;
    return pulses;
  };

  // The rev-1 beacon of effect 0.
  uint8_t digits[BEACON_DIGITS];
  encode_beacon_digits(0, 1, digits);
  int32_t digit_sum = 0;
  for (int i = 0; i < BEACON_DIGITS; ++i)
    digit_sum += digits[i];
  const int32_t last_start = cfg.W / 2 - cfg.beacon_frame_cols(digit_sum) - 1;
  // The payload-sized window spans more than one column.
  HS_EXPECT_GT(last_start, cfg.W / 4);

  // On-time at the beacon point: the frame schedules and emits fully.
  const PulseCounts on_time = run(cfg.W / 4);
  HS_EXPECT_EQ(on_time.beacon,
               static_cast<uint32_t>(digit_sum + BEACON_DIGITS));
  HS_EXPECT_EQ(on_time.half, symbol_pulse_count(Symbol::HALF));
  // The last admissible start still emits.
  const PulseCounts last = run(last_start);
  HS_EXPECT_EQ(last.beacon, static_cast<uint32_t>(digit_sum + BEACON_DIGITS));
  HS_EXPECT_EQ(last.half, symbol_pulse_count(Symbol::HALF));
  HS_EXPECT_EQ(late_dropped, 0u);
  // A late start is censored; the HALF boundary still emits.
  const PulseCounts late = run(last_start + 1);
  HS_EXPECT_EQ(late.beacon, 0u);
  HS_EXPECT_EQ(late.half, symbol_pulse_count(Symbol::HALF));
  // The skip is counted once for the revolution, not once per late tick.
  HS_EXPECT_EQ(late_dropped, 1u);
  // Resuming part-way through the last admissible column is late too: the
  // frame's last pulse may trail its due time by the emitter's lateness budget.
  const PulseCounts sub_col_late = run(last_start, COL / 2 + COL / 8);
  HS_EXPECT_EQ(sub_col_late.beacon, 0u);
  HS_EXPECT_EQ(sub_col_late.half, symbol_pulse_count(Symbol::HALF));
  HS_EXPECT_EQ(late_dropped, 1u);
}

/**
 * @brief Verifies a master coast past 2^31 cycles is counted and recovered
 *        rather than wedging the flywheel silently.
 * @details fold() reads (now - epoch_cycles) as int32 and reports no crossing on
 *          a negative one; the master re-anchors its flywheel.
 */
inline void test_master_fold_stall_recovers() {
  const Config cfg = test_config();
  const uint32_t period = cfg.cycles_per_half_rev;

  SyncBoard m(cfg);
  const uint32_t T0 = 1000000u;
  m.seed(T0, /*is_master=*/true);
  m.tick(T0 + 2u * period, nullptr);
  HS_EXPECT_EQ(m.telemetry_snapshot().master_stalls, 0u);
  const uint32_t flips_before = m.telemetry_snapshot().flips;
  HS_EXPECT_GT(flips_before, 0u);

  // Resume past the int32 horizon. The epoch trails `now` by more than 2^31, so
  // fold() cannot recover the elapsed crossings in this modular window.
  const uint32_t stalled = T0 + 2u * period + 0x90000000u;
  Flywheel probe(cfg);
  probe.seed(T0 + 2u * period);
  HS_EXPECT_TRUE(probe.fold_stalled(stalled));
  HS_EXPECT_FALSE(probe.fold(stalled).crossed);

  m.tick(stalled, nullptr);
  HS_EXPECT_EQ(m.telemetry_snapshot().master_stalls, 1u);

  // The flywheel is anchored on `stalled` again, so ordinary half-rev wakes
  // resume crossing boundaries.
  m.tick(stalled + period, nullptr);
  m.tick(stalled + 2u * period, nullptr);
  HS_EXPECT_GT(m.telemetry_snapshot().flips, flips_before);
  HS_EXPECT_EQ(m.telemetry_snapshot().master_stalls, 1u);
}

/**
 * @brief Verifies the first boundary crossed after a fold-stall recovery still
 *        flips.
 * @details The re-anchor stamps ZERO whatever the pre-stall identity was, so a
 *          master whose last flip was HALF meets that same identity again on the
 *          next crossing.
 */
inline void test_master_fold_stall_recovery_flips() {
  const Config cfg = test_config();
  const uint32_t period = cfg.cycles_per_half_rev;

  SyncBoard m(cfg);
  const uint32_t T0 = 1000000u;
  m.seed(T0, /*is_master=*/true);
  // A single fold leaves HALF as the last flipped boundary — the identity the
  // re-seed's ZERO reproduces on the very next crossing.
  m.tick(T0 + period, nullptr);
  const uint32_t flips_before = m.telemetry_snapshot().flips;
  HS_EXPECT_EQ(flips_before, 1u);

  const uint32_t stalled = T0 + period + 0x90000000u;
  m.tick(stalled, nullptr);
  HS_EXPECT_EQ(m.telemetry_snapshot().master_stalls, 1u);
  // The re-anchor lands the epoch on `stalled`, so nothing crosses on that tick.
  HS_EXPECT_EQ(m.telemetry_snapshot().flips, flips_before);

  const TickActions a = m.tick(stalled + period, nullptr);
  HS_EXPECT_TRUE(a.flip);
  HS_EXPECT_EQ(m.telemetry_snapshot().flips, flips_before + 1u);
}

// ── Master beacon tail quiet (§6.4) ─────────────────────────────────────────

/**
 * @brief Verifies every beacon the master starts leaves the receiver's quiet
 *        window between the frame's last pulse and the HALF boundary burst.
 * @details Sweeps every resume column of [W/4, W/2) with the widest and a
 *          narrow digit pattern.
 */
inline void test_beacon_tail_quiet() {
  Config cfg = test_config(64);
  // Revolution 63 is beacon-due at this cadence, so all four data digits reach
  // 7 — the widest frame index 63 of a full roster can encode.
  cfg.beacon_period_revs = 31;
  cfg.rejoin_budget_revs = cfg.rejoin_bound_revs();
  HS_EXPECT_STREQ(cfg.valid(), nullptr);
  const uint32_t period = cfg.cycles_per_half_rev;
  const uint32_t STEP = COL / 8u;

  // Resume the master's first post-ZERO tick of the beacon-due revolution at
  // `resume_col`, carrying the (index, rev) payload; return the beacon pulse
  // count and report the cycles between the frame's last pulse and the first
  // pulse of the HALF burst.
  auto run = [&](int32_t resume_col, int32_t index, uint32_t rev,
                 uint32_t *tail_gap) -> int {
    SyncBoard m(cfg);
    const uint32_t epoch1 = start_beacon_rev(m, cfg);
    content_mut(m).effect_index = index;
    content_mut(m).rev_in_effect = rev;

    const uint32_t half_at = epoch1 + period;
    int pulses = 0;
    uint32_t last_beacon = 0;
    *tail_gap = 0;
    for (uint32_t t = epoch1 + static_cast<uint32_t>(resume_col) * COL;
         t <= half_at + 8u * COL; t += STEP) {
      if (!m.tick(t, nullptr).pulse)
        continue;
      if (t < half_at) {
        ++pulses;
        last_beacon = t;
      } else if (pulses > 0 && *tail_gap == 0) {
        *tail_gap = t - last_beacon;
      }
    }
    return pulses;
  };

  int widest = 0;
  int narrow = 0;
  for (int32_t c = cfg.W / 4; c < cfg.W / 2; ++c) {
    uint32_t gap = 0;
    if (run(c, 63, 63, &gap) > 0) {
      ++widest;
      HS_EXPECT_GE(gap, cfg.acquire_quiet_cycles());
    }
    gap = 0;
    if (run(c, 0, 1, &gap) > 0) {
      ++narrow;
      HS_EXPECT_GE(gap, cfg.acquire_quiet_cycles());
    }
  }
  // Non-vacuity: the on-time beacon point is still admitted.
  HS_EXPECT_GT(widest, 0);
  // A short payload buys back start columns the worst-case bound censors.
  HS_EXPECT_GT(narrow, widest);
}

// ── Master EPOCH train window (§6.3.1) ──────────────────────────────────────

/**
 * @brief Verifies the master's EPOCH train occupies exactly the R+1 ZERO
 *        boundaries B..B+R even when a copy self-censors, so every copy stays
 *        inside the receiver's invertible j window.
 * @details A full-column-late resume at B censors the primary copy (§5.2).
 *          Pulses per burst window: 5 = ZERO_EPOCH, 3 = plain ZERO.
 */
inline void test_master_epoch_train_bounded() {
  const Config cfg = test_config();
  const uint32_t rev_cycles = 2u * cfg.cycles_per_half_rev;
  const uint32_t STEP = COL / 8;
  const int32_t PROBED_REVS = 9;

  SyncBoard m(cfg);
  const uint32_t T0 = 1000000u;
  m.seed(T0, /*is_master=*/true);
  // Seeded at boundary ZERO with rev_in_effect 0, so the crossing that starts
  // the train (rev_in_effect == revs_per_effect) is exactly this instant.
  const uint32_t b = T0 + cfg.revs_per_effect * rev_cycles;
  for (uint32_t t = T0 + STEP; t + COL < b; t += STEP)
    m.tick(t, nullptr);

  // Pulses per ZERO burst window; the beacon point (W/4) and HALF are outside.
  int pulses[PROBED_REVS] = {};
  for (uint32_t t = b + COL;
       t < b + static_cast<uint32_t>(PROBED_REVS) * rev_cycles; t += STEP) {
    if (!m.tick(t, nullptr).pulse)
      continue;
    for (int32_t k = 0; k < PROBED_REVS; ++k) {
      const uint32_t off = t - (b + static_cast<uint32_t>(k) * rev_cycles);
      if (off < 12u * COL) {
        ++pulses[k];
        break;
      }
    }
  }

  HS_EXPECT_EQ(pulses[0], 0); // primary censored by the late resume
  for (int32_t k = 1; k <= cfg.epoch_repeats; ++k)
    HS_EXPECT_EQ(pulses[k], 5);
  for (int32_t k = cfg.epoch_repeats + 1; k < PROBED_REVS; ++k)
    HS_EXPECT_EQ(pulses[k], 3);
}

} // namespace hs_test::pov_sync_tests
