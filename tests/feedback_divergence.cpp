/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/**
 * @file
 * @brief Divergence trace for perturbations of the feedback colour path.
 * @details Drives split Filter::Pixel::Feedback frames from a fixed seed with
 * sustained emission, then either dumps every frame or compares two dumps frame
 * by frame. A flat or decaying trace means the perturbation is absorbed; a
 * rising one means it compounds.
 *
 * The compared paths are compile-time choices, so two builds are needed:
 *
 *   (at the base revision)  feedback_divergence --dump base.bin
 *   (with the change)       feedback_divergence --dump alt.bin
 *                           feedback_divergence --compare base.bin alt.bin
 *
 * --check-comparator <base> <alt> verifies equal dumps, mutates one byte in
 * alt, and requires the comparator to reject it; alt must be disposable.
 *
 * Emission and noise advance are pure functions of the frame index.
 */
// The Windows CRT deprecates fopen.
#define _CRT_SECURE_NO_WARNINGS

#include "tests/test_fixture.h"
#include "core/render/filter.h"
#include "core/render/filter/pixel_feedback.h"

#include <charconv>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iterator>
#include <system_error>
#include <vector>

namespace {

constexpr int W = 288, H = 144;
constexpr int CHANS = W * H * 3;

/** @brief One preset's flush driver: fixed seed, deterministic emission. */
struct Run {
  using Stage = Filter::Pixel::Feedback<W, H>;
  using Pipe = Pipeline<W, H, Stage>;

  hs_test::StubEffect fx{W, H, pipeline_config<Pipe>()};
  Feedback::Style style;
  Animation::NoiseParams noise;
  Pipe pipe{Stage(style)};

  explicit Run(const Feedback::Style &s) : style(s) {
    style.noise = &noise;
    style.sync_noise();
    style.sync_hue();
    pipe.get<Stage>().init_storage(persistent_arena);
  }

  // Saturated primaries drive the gamut-clip path.
  void seed() {
    {
      Canvas c(fx);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          switch (((x / 24) + (y / 24)) % 6) {
          case 0:
            c(x, y) = Pixel(65535, 0, 0);
            break;
          case 1:
            c(x, y) = Pixel(0, 65535, 0);
            break;
          case 2:
            c(x, y) = Pixel(0, 0, 65535);
            break;
          case 3:
            c(x, y) = Pixel(65535, 65535, 0);
            break;
          case 4:
            c(x, y) = Pixel(65535, 0, 65535);
            break;
          default:
            c(x, y) = Pixel(60000, 20000, 5000);
            break;
          }
        }
    }
    fx.advance_display();
  }

  // Fresh geometry keeps the image from decaying to black.
  template <typename Frame>
  static void emit(Frame &plotter, Canvas &c, int frame) {
    static constexpr Pixel PRIMARIES[] = {
        {65535, 0, 0}, {0, 65535, 0}, {0, 0, 65535}, {65535, 65535, 0}};
    const Pixel color = PRIMARIES[(frame / 7) % 4];
    const float t = frame * 0.05f;
    const int cx = (int)(W * 0.5f + W * 0.30f * math::fast_cosf(t));
    const int cy = (int)(H * 0.5f + H * 0.30f * math::fast_sinf(t * 0.7f));
    for (int dy = -10; dy <= 10; ++dy)
      for (int dx = -10; dx <= 10; ++dx) {
        if (dx * dx + dy * dy > 100)
          continue;
        const int x = ((cx + dx) % W + W) % W;
        const int y = cy + dy;
        if (y < 0 || y >= H)
          continue;
        plotter.plot(c, x, y, color, 0.0f, 1.0f);
      }
  }

  void step(int frame) {
    noise.time += 1.0f / 16.0f;
    {
      Canvas c(fx);
      emit(pipe.begin_split_frame(c, 1.0f), c, frame);
      pipe.finish_frame(c);
    }
    fx.advance_display();
  }
};

const struct {
  const char *name;
  Feedback::Style style;
} PRESETS[] = {{"Smoke", Feedback::Style::Smoke()},
               {"LooseWormhole", Feedback::Style::LooseWormhole()}};
constexpr int NPRESET = static_cast<int>(std::size(PRESETS));

int fail_dump(FILE *f, const char *path, const char *operation) {
  fprintf(stderr, "%s: cannot %s divergence dump\n", path, operation);
  if (f && fclose(f) != 0)
    fprintf(stderr, "%s: cannot close incomplete dump\n", path);
  if (remove(path) != 0)
    fprintf(stderr, "%s: incomplete dump could not be removed\n", path);
  return 1;
}

/** @brief Writes every frame of every preset to `path`. */
int dump(const char *path, int frames) {
  FILE *f = fopen(path, "wb");
  if (!f) {
    std::fprintf(stderr, "cannot open %s for writing\n", path);
    return 1;
  }
  const int MAGIC = 0x46424456; // "FBDV"
  const int NP = NPRESET;
  if (fwrite(&MAGIC, sizeof(MAGIC), 1, f) != 1 ||
      fwrite(&frames, sizeof(frames), 1, f) != 1 ||
      fwrite(&NP, sizeof(NP), 1, f) != 1)
    return fail_dump(f, path, "write header of");

  std::vector<uint16_t> row(CHANS);
  for (int p = 0; p < NPRESET; ++p) {
    hs_test::reset_globals();
    // The split frame holds its scratch A allocations until finish_frame().
    constexpr size_t ALIGN = alignof(std::max_align_t);
    constexpr ArenaSplit SPLIT{(Run::Stage::split_scratch_bytes() +
                                DEFAULT_SCRATCH_A_SIZE + ALIGN - 1) &
                                   ~(ALIGN - 1),
                               DEFAULT_SCRATCH_B_SIZE};
    static_assert(Run::Stage::transient_scratch_bytes() <=
                      DEFAULT_SCRATCH_A_SIZE,
                  "feedback composite exceeds the default scratch_a budget");
    SPLIT.configure();
    Run r(PRESETS[p].style);
    r.seed();
    for (int i = 0; i < frames; ++i) {
      r.step(i);
      uint16_t *dst = row.data();
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          const Pixel &px = r.fx.get_pixel(x, y);
          *dst++ = px.r;
          *dst++ = px.g;
          *dst++ = px.b;
        }
      if (fwrite(row.data(), sizeof(uint16_t), CHANS, f) != CHANS)
        return fail_dump(f, path, "write frame of");
    }
  }
  if (fclose(f) != 0)
    return fail_dump(nullptr, path, "finalize");
  for (int p = 0; p < NPRESET; ++p)
    printf("dumped %s: %d frames\n", PRESETS[p].name, frames);
  return 0;
}

std::vector<uint16_t> load(const char *path, int &frames, int &np) {
  FILE *f = fopen(path, "rb");
  if (!f) {
    std::fprintf(stderr, "cannot open %s\n", path);
    exit(1);
  }
  int magic = 0;
  if (fread(&magic, sizeof(magic), 1, f) != 1 || magic != 0x46424456) {
    std::fprintf(stderr, "%s: not a divergence dump\n", path);
    exit(1);
  }
  size_t got = fread(&frames, sizeof(frames), 1, f);
  got += fread(&np, sizeof(np), 1, f);
  if (got != 2) {
    std::fprintf(stderr, "%s: truncated header\n", path);
    exit(1);
  }
  std::error_code error;
  const auto bytes = std::filesystem::file_size(path, error);
  constexpr size_t HEADER_BYTES = 3 * sizeof(int);
  constexpr size_t FRAME_BYTES = CHANS * sizeof(uint16_t);
  if (error || frames <= 0 || np != NPRESET || bytes < HEADER_BYTES ||
      (bytes - HEADER_BYTES) % FRAME_BYTES != 0 ||
      (bytes - HEADER_BYTES) / FRAME_BYTES !=
          static_cast<uint64_t>(frames) * static_cast<uint64_t>(np)) {
    std::fprintf(stderr, "%s: invalid dump dimensions or file size\n", path);
    fclose(f);
    exit(1);
  }
  const auto channels = (bytes - HEADER_BYTES) / sizeof(uint16_t);
  std::vector<uint16_t> data;
  if (channels > data.max_size()) {
    std::fprintf(stderr, "%s: dump exceeds addressable buffer size\n", path);
    fclose(f);
    exit(1);
  }
  data.resize(static_cast<size_t>(channels));
  if (fread(data.data(), sizeof(uint16_t), data.size(), f) != data.size()) {
    std::fprintf(stderr, "%s: truncated body\n", path);
    exit(1);
  }
  fclose(f);
  return data;
}

/** @brief Prints the per-frame divergence trace between two dumps. */
int compare(const char *pa, const char *pb) {
  int fa = 0, na = 0, fb = 0, nb = 0;
  std::vector<uint16_t> a = load(pa, fa, na);
  std::vector<uint16_t> b = load(pb, fb, nb);
  if (fa != fb || na != nb) {
    std::fprintf(stderr, "dump mismatch: %d frames/%d presets vs %d/%d\n", fa,
                 na, fb, nb);
    return 1;
  }
  const bool equal = a == b;

  for (int p = 0; p < na; ++p) {
    printf("\n=== %s: %d frames ===\n", PRESETS[p].name, fa);
    printf("%6s %12s %10s %10s\n", "frame", "differing", "max|d|", "mean|d|");
    int worst = 0, worst_frame = 0;
    long worst_count = 0, spikes = 0;
    uint64_t spike_chans = 0;
    long sp_first = 0, sp_second = 0;
    int sp_first_max = 0, sp_second_max = 0;
    double base_first = 0.0, base_second = 0.0;
    long nf_first = 0, nf_second = 0;

    for (int i = 0; i < fa; ++i) {
      const size_t off = ((size_t)p * fa + i) * CHANS;
      long differing = 0, over1 = 0;
      int maxd = 0;
      double sum = 0.0;
      for (int c = 0; c < CHANS; ++c) {
        const int d = std::abs((int)a[off + c] - (int)b[off + c]);
        if (!d)
          continue;
        ++differing;
        sum += d;
        if (d > 1)
          ++over1;
        if (d > maxd)
          maxd = d;
      }
      if (maxd > worst) {
        worst = maxd;
        worst_frame = i + 1;
      }
      if (differing > worst_count)
        worst_count = differing;
      const bool second = i >= fa / 2;
      if (maxd > 1) {
        ++spikes;
        spike_chans += static_cast<uint64_t>(over1);
        if (second) {
          ++sp_second;
          if (maxd > sp_second_max)
            sp_second_max = maxd;
        } else {
          ++sp_first;
          if (maxd > sp_first_max)
            sp_first_max = maxd;
        }
      }
      if (second) {
        base_second += differing;
        ++nf_second;
      } else {
        base_first += differing;
        ++nf_first;
      }
      if (i < 5 || (i + 1) % 100 == 0 || i == fa - 1)
        printf("%6d %12ld %10d %10.3f\n", i + 1, differing, maxd,
               differing ? sum / differing : 0.0);
    }
    printf("  peak: max|d| = %d LSB at frame %d; peak differing = %ld of %d "
           "(%.3f%%)\n",
           worst, worst_frame, worst_count, CHANS, 100.0 * worst_count / CHANS);
    printf("  differing/frame: first half %.1f, second half %.1f\n",
           nf_first ? base_first / nf_first : 0.0,
           nf_second ? base_second / nf_second : 0.0);
    printf("  frames with max|d|>1: %ld of %d; mean %.1f channels each\n",
           spikes, fa, spikes ? (double)spike_chans / spikes : 0.0);
    printf("  trend: first half %ld (max %d LSB), second half %ld (max %d "
           "LSB)\n",
           sp_first, sp_first_max, sp_second, sp_second_max);
  }
  return equal ? 0 : 1;
}

void usage() {
  printf(
      "usage: feedback_divergence --dump <file> [frames]\n"
      "       feedback_divergence --compare <base> <alt>\n"
      "       feedback_divergence --check-comparator <base> <alt> (mutates alt)\n");
}

} // namespace

int main(int argc, char **argv) {
  if (argc >= 3 && std::strcmp(argv[1], "--dump") == 0) {
    int frames = 1000;
    if (argc > 3) {
      const char *end = argv[3] + std::strlen(argv[3]);
      const auto parsed = std::from_chars(argv[3], end, frames);
      if (argc != 4 || parsed.ec != std::errc{} || parsed.ptr != end ||
          frames <= 0) {
        usage();
        return 1;
      }
    }
    return dump(argv[2], frames);
  }
  if (argc == 4 && std::strcmp(argv[1], "--check-comparator") == 0) {
    std::error_code error;
    for (const char *path : {argv[2], argv[3]}) {
      const auto status = std::filesystem::status(path, error);
      if (!error && !std::filesystem::exists(status))
        error = std::make_error_code(std::errc::no_such_file_or_directory);
      if (error) {
        std::fprintf(stderr, "%s: cannot stat capture: %s\n", path,
                     error.message().c_str());
        return 1;
      }
    }
    const bool same_capture =
        std::filesystem::equivalent(argv[2], argv[3], error);
    if (error) {
      std::fprintf(stderr, "%s / %s: cannot compare capture paths: %s\n",
                   argv[2], argv[3], error.message().c_str());
      return 1;
    }
    if (same_capture) {
      std::fprintf(
          stderr,
          "comparator self-check requires two distinct capture files\n");
      return 1;
    }
    if (compare(argv[2], argv[3]) != 0)
      return 1;
    FILE *file = fopen(argv[3], "r+b");
    bool mutated = false;
    if (file) {
      if (fseek(file, 3 * sizeof(int), SEEK_SET) == 0) {
        const int original = fgetc(file);
        mutated = original != EOF && fseek(file, -1, SEEK_CUR) == 0 &&
                  fputc(original ^ 1, file) != EOF;
      }
      if (fclose(file) != 0)
        mutated = false;
    }
    if (!mutated) {
      std::fprintf(stderr, "%s: cannot mutate capture\n", argv[3]);
      return 1;
    }
    if (compare(argv[2], argv[3]) != 1) {
      std::fprintf(stderr, "comparator accepted a mutated capture\n");
      return 1;
    }
    return 0;
  }
  if (argc == 4 && std::strcmp(argv[1], "--compare") == 0)
    return compare(argv[2], argv[3]);
  usage();
  return 1;
}
