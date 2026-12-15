/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file scan.h
 * @brief Umbrella for scanline rasterization. Include branch_forest.h for
 * branch forests, radial_star_surface.h for radial star surfaces and
 * mesh_motion.h for planned mesh motion.
 */

#include "core/render/scan/raster.h"
#include "core/render/scan/four_stroke.h"
#include "core/render/scan/shapes.h"
#include "core/render/scan/ring_stack.h"
#include "core/render/scan/mesh.h"
#include "core/render/scan/shader.h"
#include "core/render/scan/volume.h"
