/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/** @file engine_catalog_wasm.cpp
 * @brief Writes the operator catalog using the wasm32 ABI.
 */

#include <cstdio>
#include <string>

#include "core/render/pullback/catalog_export.h"

/** @brief Writes the catalog to standard output. @return Nonzero on failure. */
int main() {
  std::string catalog;
  Pullback::Interp::append_catalog_json(catalog);
  return std::puts(catalog.c_str()) < 0 || std::fflush(stdout) != 0;
}
