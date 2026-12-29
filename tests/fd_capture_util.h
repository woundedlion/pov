/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief File-descriptor output capture for native tests.
 */
#pragma once

#include <cstddef>
#include <cstdio>
#include <optional>
#include <string>
#include <utility>
#if defined(_WIN32)
#include <io.h>
#else
#include <cerrno>
#include <unistd.h>
#endif

namespace hs_test {

/** @brief Duplicates a file descriptor.
 * @param fd Open descriptor.
 * @return New descriptor, or -1 on failure.
 */
inline int fd_dup(int fd) {
#if defined(_WIN32)
  return _dup(fd);
#else
  return dup(fd);
#endif
}

/** @brief Duplicates a descriptor onto another, retrying EINTR on POSIX.
 * @param from Open source descriptor.
 * @param to Destination descriptor.
 * @return Nonnegative on success, or -1 on failure.
 */
inline int fd_dup2(int from, int to) {
#if defined(_WIN32)
  return _dup2(from, to);
#else
  int result;
  do {
    result = dup2(from, to);
  } while (result < 0 && errno == EINTR);
  return result;
#endif
}

/** @brief Closes a descriptor.
 * @param fd Descriptor to close.
 */
inline void fd_close(int fd) {
#if defined(_WIN32)
  _close(fd);
#else
  close(fd);
#endif
}

/** @brief Reads a stream's underlying descriptor.
 * @param file Open stream.
 * @return File descriptor, or a negative value on failure.
 */
inline int fd_fileno(std::FILE *file) {
#if defined(_WIN32)
  return _fileno(file);
#else
  return fileno(file);
#endif
}

/** @brief Runs a callable with C stdout captured in a temporary file.
 * @tparam Fn Nullary callable type.
 * @param fn Callable to run with stdout redirected.
 * @return Captured bytes, or nullopt if the capture fails.
 */
template <typename Fn> std::optional<std::string> capture_stdout(Fn &&fn) {
  struct Capture {
    std::FILE *file;
    int saved;
    ~Capture() {
      if (saved >= 0) {
        std::fflush(stdout);
        fd_dup2(saved, 1);
        fd_close(saved);
      }
      if (file)
        std::fclose(file);
    }
  } capture{nullptr, -1};
#if defined(_WIN32)
  if (tmpfile_s(&capture.file) != 0)
    return std::nullopt;
#else
  capture.file = std::tmpfile();
#endif
  if (!capture.file || std::fflush(stdout) != 0)
    return std::nullopt;
  capture.saved = fd_dup(1);
  if (capture.saved < 0 || fd_dup2(fd_fileno(capture.file), 1) < 0)
    return std::nullopt;
  std::forward<Fn>(fn)();
  const bool flushed = std::fflush(stdout) == 0;
  const bool restored = fd_dup2(capture.saved, 1) >= 0;
  fd_close(capture.saved);
  capture.saved = -1;
  if (!flushed || !restored || std::fseek(capture.file, 0, SEEK_SET) != 0)
    return std::nullopt;
  std::string text;
  char buffer[4096];
  for (size_t count;
       (count = std::fread(buffer, 1, sizeof(buffer), capture.file));)
    text.append(buffer, count);
  if (std::ferror(capture.file))
    return std::nullopt;
  return text;
}

} // namespace hs_test
