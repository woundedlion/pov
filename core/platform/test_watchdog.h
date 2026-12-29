/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Decimal integer and buffer watchdog parsing for native tests. */

#include <charconv>
#include <concepts>
#include <cstdint>
#include <string_view>

namespace hs_test {

/** @brief Parses a complete decimal integer.
 * @tparam T Destination integer type.
 * @param text Input string.
 * @param value Parsed integer on success.
 * @return Whether the entire string represents an in-range integer. */
template <std::integral T>
inline bool parse_integer(std::string_view text, T &value) {
  const char *end = text.data() + text.size();
  const auto parsed = std::from_chars(text.data(), end, value);
  return parsed.ec == std::errc{} && parsed.ptr == end;
}

/** @brief Reads the buffer watchdog override in microseconds.
 * @param text Unsigned decimal override, or null.
 * @return The override, or zero for an absent or invalid value.
 */
inline uint32_t parse_buffer_watchdog_us(const char *text) {
  uint32_t value = 0;
  return text && parse_integer(text, value) ? value : 0;
}

} // namespace hs_test
