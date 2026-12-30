/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief POV arm-column coverage assertions.
 */
#pragma once

#include "tests/test_harness.h"
#include <vector>

namespace hs_test {

/** @brief Requires one write per row in the two arm columns and none elsewhere.
 * @param cover Column-major pixel write counts.
 * @param width Number of columns.
 * @param rows Rows per column.
 * @param column_a Arm A column index.
 * @param column_b Arm B column index. */
inline void check_arm_column_coverage(const std::vector<int> &cover, int width,
                                      int rows, int column_a, int column_b) {
  HS_EXPECT_SIZE_OR_RETURN(cover, static_cast<size_t>(width) * rows);
  for (int column = 0; column < width; ++column)
    for (int row = 0; row < rows; ++row) {
      HS_CONTEXT("pixel", column, row);
      HS_EXPECT_EQ(cover[static_cast<size_t>(column) * rows + row],
                   column == column_a || column == column_b ? 1 : 0);
    }
}

} // namespace hs_test
