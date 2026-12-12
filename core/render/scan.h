/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file scan.h
 * @brief Umbrella for scanline rasterization. Branch forests and radial star
 * surfaces require branch_forest.h and radial_star_surface.h directly.
 */

#include "core/render/scan/raster.h"
#include "core/render/scan/four_stroke.h"
#include "core/render/scan/shapes.h"
#include "core/render/scan/ring_stack.h"
#include "core/render/scan/mesh.h"
#include "core/render/scan/shader.h"
#include "core/render/scan/volume.h"
