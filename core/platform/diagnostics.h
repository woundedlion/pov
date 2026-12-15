/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file diagnostics.h
 * @brief The platform surface the profiling layer stands on: the hs::log /
 *        hs::flush_log sink and the HS_OS_CYCLES cycle-counter read.
 */

#include "core/platform/attributes.h"

#ifdef ARDUINO
#include <Arduino.h>
#include <cstdarg>
#include <cstdio>

namespace hs {
/**
 * @brief Logs one formatted line to Serial on the device.
 * @param msg printf-style format string; trailing args supply the values.
 * @details Integer-only vsniprintf (no float conversions) into a fixed
 *          stack buffer; longer lines truncate.
 */
HS_FLASH_INLINE inline void log(const char *msg, ...)
    __attribute__((format(printf, 1, 2)));
HS_FLASH_INLINE inline void log(const char *msg, ...) {
  va_list args;
  va_start(args, msg);
  char buf[256];
  vsniprintf(buf, sizeof(buf), msg, args);
  va_end(args);
  Serial.println(buf);
}

/**
 * @brief Logs a formatted fragment to Serial without terminating the line.
 * @param msg printf-style format string; trailing args supply the values.
 * @details Uses the same bounded integer-only formatting as log().
 */
HS_FLASH_INLINE inline void log_fragment(const char *msg, ...)
    __attribute__((format(printf, 1, 2)));
HS_FLASH_INLINE inline void log_fragment(const char *msg, ...) {
  va_list args;
  va_start(args, msg);
  char buf[256];
  vsniprintf(buf, sizeof(buf), msg, args);
  va_end(args);
  Serial.print(buf);
}

/** @brief Queues any buffered Serial output for transmission. */
inline void flush_log() { Serial.flush(); }
} // namespace hs

#ifdef CORE_TEENSY
#define HS_OS_CYCLES() ARM_DWT_CYCCNT
#else
#define HS_OS_CYCLES() 0
#endif

#else

#include <cstdarg>
#include <cstdio>

namespace hs {
/**
 * @brief Host log sink: receives each log() and log_fragment() call.
 * @param fmt printf-style format string.
 * @param args Format arguments.
 */
using LogSink = void (*)(const char *fmt, va_list args);

/** @brief Replaces stdout as the host log destination when non-null. */
inline LogSink host_log_sink = nullptr;

/**
 * @brief Logs one formatted line to stdout, or to host_log_sink when set.
 * @param fmt printf-style format string; trailing args supply the values.
 * @details Unbounded line length and float conversions, unlike the device
 *          sink.
 */
inline void log(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
inline void log(const char *fmt, ...) {
  va_list args;
  va_start(args, fmt);
  if (host_log_sink) {
    host_log_sink(fmt, args);
  } else {
    vprintf(fmt, args);
    printf("\n");
  }
  va_end(args);
}

/**
 * @brief Logs a formatted fragment without terminating the line, to stdout
 *        or to host_log_sink when set.
 * @param fmt printf-style format string; trailing args supply the values.
 */
inline void log_fragment(const char *fmt, ...)
    __attribute__((format(printf, 1, 2)));
inline void log_fragment(const char *fmt, ...) {
  va_list args;
  va_start(args, fmt);
  if (host_log_sink)
    host_log_sink(fmt, args);
  else
    vprintf(fmt, args);
  va_end(args);
}

/** @brief Flushes stdout. */
inline void flush_log() { fflush(stdout); }
} // namespace hs

/// Cycle-counter read: DWT CYCCNT on Teensy, 0 elsewhere.
#define HS_OS_CYCLES() 0

#endif

namespace hs {
/** @brief Build-time default for foreground telemetry logging. */
#ifdef HS_DEBUG_TELEMETRY
inline constexpr bool DEBUG_TELEMETRY_DEFAULT = true;
#else
inline constexpr bool DEBUG_TELEMETRY_DEFAULT = false;
#endif

/** @brief Global debug-logging toggle; off by default. */
inline bool debug = false;

/**
 * @brief Enables or disables debug telemetry from foreground code.
 * @param enabled New value of `hs::debug`.
 */
inline void configure_debug_telemetry(bool enabled = DEBUG_TELEMETRY_DEFAULT) {
  debug = enabled;
}
} // namespace hs
