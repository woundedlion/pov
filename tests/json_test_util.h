/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Minimal JSON reader for test documents and catalogs.
 */
#pragma once

#include <bit>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <string_view>
#include <vector>

namespace hs_test {

/** @brief Minimal parsed JSON value. */
struct JsonValue {
  enum class Kind : uint8_t { NUL, BOOLEAN, NUMBER, STRING, ARRAY, OBJECT };
  Kind kind = Kind::NUL;
  bool boolean = false;
  double number = 0.0;
  std::string text;
  std::vector<JsonValue> items;
  std::vector<std::string> member_keys;
  std::vector<JsonValue> member_values;

  const JsonValue *find(std::string_view key) const {
    if (kind != Kind::OBJECT)
      return nullptr;
    for (size_t index = 0; index < member_keys.size(); ++index)
      if (member_keys[index] == key)
        return &member_values[index];
    return nullptr;
  }
};

/** @brief Fail-stop recursive-descent JSON parser over a document string. */
struct JsonParser {
  std::string_view source;
  size_t position = 0;
  bool failed = false;

  void skip_space() {
    while (position < source.size() &&
           (source[position] == ' ' || source[position] == '\t' ||
            source[position] == '\n' || source[position] == '\r'))
      ++position;
  }

  /** @brief True when parsing succeeded through the document's trailing space. */
  bool complete() {
    skip_space();
    return !failed && position == source.size();
  }

  bool consume(char expected) {
    skip_space();
    if (position < source.size() && source[position] == expected) {
      ++position;
      return true;
    }
    failed = true;
    return false;
  }

  unsigned parse_hex_quad() {
    if (position + 4 > source.size()) {
      failed = true;
      return 0;
    }
    unsigned code = 0;
    for (int digit = 0; digit < 4; ++digit) {
      const char h = source[position++];
      code <<= 4;
      if (h >= '0' && h <= '9')
        code |= static_cast<unsigned>(h - '0');
      else if (h >= 'a' && h <= 'f')
        code |= static_cast<unsigned>(h - 'a' + 10);
      else if (h >= 'A' && h <= 'F')
        code |= static_cast<unsigned>(h - 'A' + 10);
      else
        failed = true;
    }
    return code;
  }

  std::string parse_string() {
    std::string result;
    if (!consume('"'))
      return result;
    while (position < source.size() && source[position] != '"') {
      char c = source[position++];
      if (static_cast<unsigned char>(c) < 0x20) {
        failed = true;
        return result;
      }
      if (c != '\\') {
        result.push_back(c);
        continue;
      }
      if (position >= source.size())
        break;
      const char escape = source[position++];
      switch (escape) {
      case '"':
      case '\\':
      case '/':
        result.push_back(escape);
        break;
      case 'b':
        result.push_back('\b');
        break;
      case 'f':
        result.push_back('\f');
        break;
      case 'n':
        result.push_back('\n');
        break;
      case 'r':
        result.push_back('\r');
        break;
      case 't':
        result.push_back('\t');
        break;
      case 'u': {
        unsigned code = parse_hex_quad();
        if (code >= 0xD800 && code <= 0xDBFF) {
          if (source.substr(position, 2) != "\\u") {
            failed = true;
            return result;
          }
          position += 2;
          const unsigned low = parse_hex_quad();
          if (low < 0xDC00 || low > 0xDFFF) {
            failed = true;
            return result;
          }
          code = 0x10000 + ((code - 0xD800) << 10) + (low - 0xDC00);
        } else if (code >= 0xDC00 && code <= 0xDFFF) {
          failed = true;
          return result;
        }
        if (code < 0x80) {
          result.push_back(static_cast<char>(code));
        } else if (code < 0x800) {
          result.push_back(static_cast<char>(0xC0 | (code >> 6)));
          result.push_back(static_cast<char>(0x80 | (code & 0x3F)));
        } else if (code < 0x10000) {
          result.push_back(static_cast<char>(0xE0 | (code >> 12)));
          result.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3F)));
          result.push_back(static_cast<char>(0x80 | (code & 0x3F)));
        } else {
          result.push_back(static_cast<char>(0xF0 | (code >> 18)));
          result.push_back(static_cast<char>(0x80 | ((code >> 12) & 0x3F)));
          result.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3F)));
          result.push_back(static_cast<char>(0x80 | (code & 0x3F)));
        }
        break;
      }
      default:
        failed = true;
        return result;
      }
    }
    if (!consume('"'))
      failed = true;
    return result;
  }

  JsonValue parse_value() {
    JsonValue value;
    skip_space();
    if (failed || position >= source.size()) {
      failed = true;
      return value;
    }
    const char c = source[position];
    if (c == '{') {
      ++position;
      value.kind = JsonValue::Kind::OBJECT;
      skip_space();
      if (position < source.size() && source[position] == '}') {
        ++position;
        return value;
      }
      do {
        skip_space();
        std::string key = parse_string();
        if (value.find(key)) {
          failed = true;
          return value;
        }
        if (!consume(':'))
          return value;
        JsonValue member = parse_value();
        value.member_keys.push_back(std::move(key));
        value.member_values.push_back(std::move(member));
        skip_space();
      } while (!failed && position < source.size() && source[position] == ',' &&
               ++position);
      consume('}');
      return value;
    }
    if (c == '[') {
      ++position;
      value.kind = JsonValue::Kind::ARRAY;
      skip_space();
      if (position < source.size() && source[position] == ']') {
        ++position;
        return value;
      }
      do {
        value.items.push_back(parse_value());
        skip_space();
      } while (!failed && position < source.size() && source[position] == ',' &&
               ++position);
      consume(']');
      return value;
    }
    if (c == '"') {
      value.kind = JsonValue::Kind::STRING;
      value.text = parse_string();
      return value;
    }
    if (source.substr(position, 4) == "true") {
      position += 4;
      value.kind = JsonValue::Kind::BOOLEAN;
      value.boolean = true;
      return value;
    }
    if (source.substr(position, 5) == "false") {
      position += 5;
      value.kind = JsonValue::Kind::BOOLEAN;
      return value;
    }
    if (source.substr(position, 4) == "null") {
      position += 4;
      return value;
    }
    value.kind = JsonValue::Kind::NUMBER;
    char *end = nullptr;
    const size_t start = position;
    auto digit = [&](size_t index) {
      return index < source.size() && source[index] >= '0' &&
             source[index] <= '9';
    };
    if (source[position] == '-')
      ++position;
    if (position < source.size() && source[position] == '0')
      ++position;
    else if (digit(position) && source[position] != '0') {
      while (digit(position))
        ++position;
    } else {
      failed = true;
      return value;
    }
    if (position < source.size() && source[position] == '.') {
      ++position;
      if (!digit(position))
        failed = true;
      while (digit(position))
        ++position;
    }
    if (position < source.size() &&
        (source[position] == 'e' || source[position] == 'E')) {
      ++position;
      if (position < source.size() &&
          (source[position] == '+' || source[position] == '-'))
        ++position;
      if (!digit(position))
        failed = true;
      while (digit(position))
        ++position;
    }
    const std::string number(source.substr(start, position - start));
    value.number = std::strtod(number.c_str(), &end);
    constexpr uint64_t EXPONENT = 0x7ff0000000000000ULL;
    failed |= end != number.c_str() + number.size() ||
              (std::bit_cast<uint64_t>(value.number) & EXPONENT) == EXPONENT;
    return value;
  }
};

} // namespace hs_test
