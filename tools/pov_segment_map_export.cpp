/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file pov_segment_map_export.cpp
 * @brief Exports segment wiring, sampled columns and clip bands as JSON.
 * @details Regenerate hardware/pov_segment_map.json in a POSIX shell:
 * @code
 *   cmake --build --preset tests --target pov_segment_map_gen
 *   build/tests/tests/pov_segment_map_gen > hardware/pov_segment_map.json
 * @endcode
 */
#include <cstdio>
#include <iterator>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

#include "hardware/pov_segment_map.h"

namespace {

/** @brief Physical strip configuration. */
struct Config {
  int leds;     /**< S: total LEDs across both arms. */
  int segments; /**< N: segment count (power of two <= 8). */
};

/// LED and segment counts in the reference map.
constexpr Config CONFIGS[] = {
    {288, 2}, {288, 4}, {288, 8}, {8, 4}, {8, 8},
};

/// Canvas widths sampled for each strip configuration.
constexpr int WIDTHS[] = {8, 96, 288};

/// Number of exported strip configurations.
constexpr int CONFIG_COUNT = static_cast<int>(std::size(CONFIGS));
/// Number of sampled canvas widths.
constexpr int WIDTH_COUNT = static_cast<int>(std::size(WIDTHS));

/**
 * @brief Emits one segment's mapping as a JSON object on a single line.
 * @param m Segment mapping from pov::segment_map.
 * @param pps LEDs per segment (S / N).
 * @param cfg LED and segment counts.
 * @param tail Separator after the object: "," unless this is the last segment.
 */
void emit_segment(const pov::SegmentMap &m, int pps, const Config &cfg,
                  const char *tail) {
  std::printf("        { \"arm_b\": %s,", m.arm_b ? "true" : "false");
  std::printf(" \"y_base\": %d, \"y_step\": %d,", m.y_base, m.y_step);
  std::printf(" \"y\": [");
  for (int i = 0; i < pps; i++)
    std::printf("%s%d", i ? ", " : "", pov::segment_y(m, i));
  std::printf("], \"clips\": [");
  for (int i = 0; i < WIDTH_COUNT; ++i) {
    for (bool first_half : {false, true}) {
      const auto clip =
          pov::segment_clip(m, first_half, cfg.leds, cfg.segments, WIDTHS[i]);
      std::printf("%s{ \"width\": %d, \"first_half\": %s,",
                  (i || first_half) ? ", " : "", WIDTHS[i],
                  first_half ? "true" : "false");
      std::printf(" \"y0\": %d, \"y1\": %d, \"x0\": %d, \"x1\": %d }", clip.y0,
                  clip.y1, clip.x0, clip.x1);
    }
  }
  std::printf("] }%s\n", tail);
}

/**
 * @brief Emits one (S, N) config's segment table.
 * @param cfg LED and segment counts.
 * @param tail Separator after the object: "," unless this is the last config.
 */
void emit_config(const Config &cfg, const char *tail) {
  const int s = cfg.leds;
  const int n = cfg.segments;
  const int rows = s / 2;
  const int pps = s / n;
  std::printf("    {\n");
  std::printf("      \"leds\": %d,\n", s);
  std::printf("      \"segment_count\": %d,\n", n);
  std::printf("      \"rows\": %d,\n", rows);
  std::printf("      \"pps\": %d,\n", pps);
  std::printf("      \"segments\": [\n");
  for (int id = 0; id < n; id++)
    emit_segment(pov::segment_map(id, s, n), pps, cfg, id == n - 1 ? "" : ",");
  std::printf("      ]\n");
  std::printf("    }%s\n", tail);
}

/**
 * @brief Emits arm columns at the origin and both sides of the wrap boundary.
 * @param w Canvas width.
 * @param tail Separator after the object: "," unless this is the last width.
 */
void emit_x_cols(int w, const char *tail) {
  const int arm_a = pov::segment_x_col(false, 0, w);
  const int arm_b = pov::segment_x_col(true, 0, w);
  std::printf("    { \"width\": %d,", w);
  std::printf(" \"arm_a\": %d, \"arm_b\": %d, \"samples\": [", arm_a, arm_b);
  const int xs[] = {0, w / 2 - 1, w / 2, w - 1};
  for (size_t i = 0; i < std::size(xs); ++i) {
    const int x = xs[i];
    std::printf("%s{ \"x\": %d, \"arm_a\": %d, \"arm_b\": %d }", i ? ", " : "",
                x, pov::segment_x_col(false, x, w),
                pov::segment_x_col(true, x, w));
  }
  std::printf("] }%s\n", tail);
}

} // namespace

/** @brief Writes the reference segment map to standard output.
 * @return Zero on success or one on output failure. */
int main() {
#ifdef _WIN32
  if (_setmode(_fileno(stdout), _O_BINARY) == -1) {
    std::perror("pov_segment_map_gen: cannot set binary stdout");
    return 1;
  }
#endif
  std::printf("{\n");
  std::printf("  \"source\": \"hardware/pov_segment_map.h\",\n");
  std::printf("  \"generator\": \"tools/pov_segment_map_export.cpp\",\n");
  std::printf("  \"configs\": [\n");
  for (int c = 0; c < CONFIG_COUNT; c++)
    emit_config(CONFIGS[c], c == CONFIG_COUNT - 1 ? "" : ",");
  std::printf("  ],\n");
  std::printf("  \"x_cols\": [\n");
  for (int i = 0; i < WIDTH_COUNT; i++)
    emit_x_cols(WIDTHS[i], i == WIDTH_COUNT - 1 ? "" : ",");
  std::printf("  ]\n");
  std::printf("}\n");
  if (std::fflush(stdout) != 0 || std::ferror(stdout)) {
    std::perror("pov_segment_map_gen: stdout");
    return 1;
  }
  return 0;
}
