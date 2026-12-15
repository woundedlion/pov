/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

#pragma once
/** @file
 * @brief Branch growth workbench storage limits.
 */

#include "core/animation/branch_growth.h"

namespace wasm_branch {

/// Fixed-capacity branching simulation sized for ForkFest's test configurations in Plot and Scan.
using WorkbenchBranchSim = Animation::BranchGrowth<144, 197632, 1536, 512, 768>;

/// Session arena for the pool, handles, tips and events.
inline constexpr size_t ARENA_BYTES = 262144u;

} // namespace wasm_branch
