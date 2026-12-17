/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

#include <cstdio>
#include <cstring>
#include <iterator>

#include "hardware/pov_sync_protocol.h"
#include "targets/effects.h"

namespace {
struct ShowRow {
  const char *name;
  unsigned int seconds;
};

void print_duration(unsigned long long seconds, bool always_hours) {
  const unsigned long long hours = seconds / 3600;
  const unsigned long long minutes = seconds / 60 % 60;
  const unsigned long long rem_seconds = seconds % 60;
  if (always_hours || hours > 0) {
    std::printf("%02llu:%02llu:%02llu", hours, minutes, rem_seconds);
  } else {
    std::printf("   %02llu:%02llu", minutes, rem_seconds);
  }
}
} // namespace

int main() {
  constexpr ShowRow SHOW_ROWS[] = {
#define HS_PHANTASM_ROW(name, duration_seconds) {#name, duration_seconds},
#include "targets/Phantasm/phantasm_playlist_rows.h"
  };
  constexpr pov::sync::Config SYNC{};
  constexpr unsigned int REVS_PER_SECOND = HS_SHOW_FRAMES_PER_SECOND / 2;
  constexpr unsigned int TRANSITION_REVS =
      SYNC.epoch_repeats + SYNC.commit_revs;

  int index_width = 1;
  for (size_t n = std::size(SHOW_ROWS); n >= 10; n /= 10)
    ++index_width;

  int name_width = static_cast<int>(std::strlen("Transitions"));
  for (const ShowRow &row : SHOW_ROWS) {
    const int len = static_cast<int>(std::strlen(row.name));
    if (len > name_width)
      name_width = len;
  }

  unsigned long long total_revs = 0;
  size_t index = 0;
  for (const ShowRow &row : SHOW_ROWS) {
    ++index;
    std::printf("%*zu. %-*s  ", index_width, index, name_width, row.name);
    print_duration(row.seconds, false);
    std::putchar('\n');
    total_revs +=
        static_cast<unsigned long long>(row.seconds) * REVS_PER_SECOND +
        TRANSITION_REVS;
  }

  const unsigned long long transition_revs =
      static_cast<unsigned long long>(std::size(SHOW_ROWS)) * TRANSITION_REVS;
  const unsigned long long transition_seconds =
      (transition_revs + REVS_PER_SECOND / 2) / REVS_PER_SECOND;
  std::printf("%*s  %-*s  ", index_width, "", name_width, "Transitions");
  print_duration(transition_seconds, false);
  std::putchar('\n');

  const int rule_width = index_width + 2 + name_width + 2 + 8;
  for (int i = 0; i < rule_width; ++i)
    std::putchar('-');
  std::putchar('\n');

  const auto total_seconds =
      (total_revs + REVS_PER_SECOND / 2) / REVS_PER_SECOND;
  std::printf("%*s  %-*s  ", index_width, "", name_width, "Total");
  print_duration(total_seconds, true);
  std::putchar('\n');
}
