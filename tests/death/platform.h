/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Platform dependencies and executable path for death-test children. */

#include <cerrno>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>

#if !defined(_WIN32)
#include <csignal> // SIGILL / SIGTRAP
#include <fcntl.h> // open / O_WRONLY for the capture file
#include <sys/stat.h>
#include <sys/wait.h> // WIFSIGNALED / WTERMSIG / WIFEXITED / WEXITSTATUS
#include <unistd.h>   // fork / execv / dup2 / close / _exit — shell-free spawn
#else
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#undef near
#undef far
#include <process.h> // _getpid
#endif

namespace hs_test::death_tests {

/**
 * @brief Accessor for the running test binary path, used to re-exec self.
 * @return Reference to the static char-pointer slot; captured in main().
 */
inline const char *&self_exe() {
  static const char *s = nullptr;
  return s;
}

/**
 * @brief Captures the executable path for child processes.
 * @param argv0 Invocation path, used on POSIX.
 */
inline void set_self_exe(const char *argv0) {
#if defined(_WIN32)
  (void)argv0;
  static std::string path;
  path.resize(MAX_PATH);
  for (;;) {
    const DWORD length = GetModuleFileNameA(nullptr, path.data(),
                                            static_cast<DWORD>(path.size()));
    if (length == 0) {
      self_exe() = nullptr;
      return;
    }
    if (length < path.size()) {
      path.resize(length);
      self_exe() = path.c_str();
      return;
    }
    path.resize(path.size() * 2);
  }
#else
  self_exe() = argv0;
  if (!argv0 || !*argv0 || std::strchr(argv0, '/'))
    return;
  const char *env = std::getenv("PATH");
  self_exe() = nullptr;
  if (!env)
    return;
  const std::string search(env);
  static std::string path;
  for (size_t start = 0;;) {
    const auto end = search.find(':', start);
    const auto dir = search.substr(start, end - start);
    path = (dir.empty() ? "." : dir) + "/" + argv0;
    struct stat st{};
    if (stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode) &&
        access(path.c_str(), X_OK) == 0) {
      self_exe() = path.c_str();
      return;
    }
    if (end == std::string::npos)
      return;
    start = end + 1;
  }
#endif
}

} // namespace hs_test::death_tests
