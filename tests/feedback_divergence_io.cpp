/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Fault injection for divergence dump writes and closes. */

/** Suppress Windows CRT warnings for standard C file functions. */
#define _CRT_SECURE_NO_WARNINGS
// These headers must precede the fwrite/fclose interposition macros.
#include "tests/test_fixture.h"
#include "core/render/filter.h"
#include "core/render/filter/pixel_feedback.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <vector>

namespace {
int write_count = 0;       ///< Write attempts in this dump.
int close_count = 0;       ///< Close attempts in this dump.
int failed_write = 0;      ///< One-based short write index, or zero to disable.
bool failed_close = false; ///< Whether to report a close failure.

/** @brief Shortens the selected write by one element.
 * @param data Source buffer.
 * @param size Bytes per element.
 * @param count Requested element count.
 * @param stream Dump stream.
 * @return Elements written. */
size_t fault_fwrite(const void *data, size_t size, size_t count, FILE *stream) {
  ++write_count;
  if (write_count == failed_write)
    return std::fwrite(data, size, count - 1, stream);
  return std::fwrite(data, size, count, stream);
}

/** @brief Closes the dump and optionally simulates a close error.
 * @param stream Dump stream.
 * @return EOF for an injected failure, otherwise the close status. */
int fault_fclose(FILE *stream) {
  ++close_count;
  const int status = std::fclose(stream);
  return failed_close ? EOF : status;
}
} // namespace

#define fwrite fault_fwrite
#define fclose fault_fclose
#define main feedback_divergence_main
#include "tests/feedback_divergence.cpp"
#undef main
#undef fclose
#undef fwrite

/** @brief Checks that failed dumps leave no partial files.
 * @param argc Argument count.
 * @param argv Program name and dump path.
 * @return Zero on success, one on test failure, two on invalid usage. */
int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  constexpr int WRITES = 3 + NPRESET;
  for (int failure = 1; failure <= WRITES + 1; ++failure) {
    write_count = 0;
    close_count = 0;
    failed_write = failure <= WRITES ? failure : 0;
    failed_close = failure == WRITES + 1;
    const int status = dump(argv[1], 1);
    if (status == 0 || std::filesystem::exists(argv[1]) ||
        write_count != (failed_write ? failed_write : WRITES) ||
        close_count != 1) {
      std::fprintf(stderr,
                   "failure %d: status=%d, partial dump retained=%d, "
                   "writes=%d, closes=%d\n",
                   failure, status, std::filesystem::exists(argv[1]),
                   write_count, close_count);
      std::remove(argv[1]);
      return 1;
    }
  }
  return 0;
}
