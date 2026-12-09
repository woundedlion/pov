/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file wasm.cpp
 * @brief Embind module entry point for the simulator WASM build.
 */

#ifdef __EMSCRIPTEN__

#include "targets/wasm/engine_bindings.h"
#include "targets/wasm/branch_growth_bindings.h"
#include "targets/wasm/mesh_ops_bindings.h"
#include "targets/wasm/palette_bindings.h"
#include "targets/wasm/math_exports.h"

/**
 * @brief Registers HolosphereEngine, ShaderChainBindings, MeshOps, PaletteOps,
 *        BranchGrowthSession, and the free math exports with Embind.
 */
EMSCRIPTEN_BINDINGS(holosphere_engine) {
  bind_ts_types();
  emscripten::constant("SHOW_FRAMES_PER_SECOND", HS_SHOW_FRAMES_PER_SECOND);
  bind_engine();
  bind_branch_growth();
  bind_mesh_ops();
  bind_palette_ops();
  bind_math_exports();
}

#endif
