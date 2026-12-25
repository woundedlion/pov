/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file generated_header_main.h
 * @brief Command line shared by the generators of committed headers. */

#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <string_view>

/** @brief Writes a generated header or verifies the committed one.
 * @param argc Argument count.
 * @param argv Optional --check followed by the header path.
 * @param tool Generator name shown in messages.
 * @param generated Expected header contents.
 * @return Zero on success, one on file error or mismatch, two on invalid usage. */
inline int generated_header_main(int argc, char **argv, std::string_view tool,
                                 const std::string &generated) {
  const bool check = argc == 3 && std::string_view(argv[1]) == "--check";
  if (!check && (argc != 2 || std::string_view(argv[1]).starts_with("--"))) {
    std::cerr << "usage: " << tool << " [--check] <header>\n";
    return 2;
  }
  if (check) {
    std::ifstream source(argv[2], std::ios::binary);
    const std::string contents{std::istreambuf_iterator<char>(source), {}};
    if (!source || contents != generated) {
      std::cerr << argv[2] << " differs from the generated header.\n"
                << "Run " << tool << ' ' << argv[2] << " to regenerate it.\n";
      return 1;
    }
    return 0;
  }

  std::ofstream output(argv[1], std::ios::binary);
  output << generated;
  output.close();
  if (!output) {
    std::cerr << "cannot write " << argv[1] << '\n';
    return 1;
  }
  return 0;
}
