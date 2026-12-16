/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Effects white-box suite and compatibility aggregate. */
#pragma once

#include <charconv>
#include <cmath>
#include <cstdlib>
#include <cstring>

#include "targets/effects.h"
#include "tests/effects/fixture.h"
#include "tests/probe_test_util.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/parameter_probe.h"
#include "tests/effects/spherical_harmonics.h"
#include "tests/effects/reaction_diffusion_gs_whitebox.h"
#include "tests/effects/reaction_diffusion_gs.h"
#include "tests/effects/reaction_diffusion_bz.h"
#include "tests/effects/hankin.h"
#include "tests/effects/dreamballs_cases.h"
#include "tests/effects/mesh_feedback.h"
#include "tests/effects/comets_cases.h"
#include "tests/effects/ash_cloud.h"
#include "tests/effects/ring_whitebox.h"
#include "tests/effects/dynamo_cases.h"
#include "tests/effects/hopf.h"
#include "tests/effects/dynamo_temporal.h"
#include "tests/effects/raymarch_cases.h"
#include "tests/effects/gnomonic_stars.h"
#include "tests/effects/fishbowl_cases.h"
#include "tests/effects/ring_spin.h"
#include "tests/effects/petal_flow.h"
#include "tests/effects/lens_cases.h"
#include "tests/effects/mobius_rings.h"
#include "tests/effects/roster_cases.h"
#include "tests/effects/four_stroke_stars.h"
#include "tests/effects/neural_storm.h"
#include "tests/effects/placed_ring_field.h"
#include "tests/effects/petal_flow_oracle.h"
#include "tests/effects/fishbowl_oracle.h"
#include "tests/effects/galaxies_tests.h"
#include "tests/effects/displacement_field.h"
#include "tests/effects/shape_shifter.h"
#include "tests/effects/islamic_stars.h"
#include "tests/effects/column_time_fidelity.h"
#include "tests/effects/mesh_capture_cases.h"

namespace hs_test {
namespace effects_tests {

/**
 * @brief Module entry point for the effects white-box suite.
 * @return Module result code from hs_test::end_module (0 on success).
 * @details Per-effect invariants with an explicit oracle; excluded from the
 * fast-math axis. HS_MESH_CAPTURE_ONLY selects profile replay at 3, handoff
 * history, strap LUT allocation and work measurement at 2, and seam cases at
 * any other nonzero value. A nonzero HS_ISLAMICSTARS_ONLY selects the
 * IslamicStars cases when HS_MESH_CAPTURE_ONLY is unset or zero. Every
 * narrowed mode first runs the mesh-seam dark-sample guards.
 */
inline int run_effects_tests() {
  hs_test::ModuleFixture fixture("effects");

  const char *islamic_only = hs_test::env_var("HS_ISLAMICSTARS_ONLY");
  const char *mesh_only = hs_test::env_var("HS_MESH_CAPTURE_ONLY");
  const int mesh_mode = mesh_only ? std::atoi(mesh_only) : 0;
  const bool islamic_mode = islamic_only && std::atoi(islamic_only) != 0;
  if (mesh_mode != 0 || islamic_mode)
    run_effect_case_mesh_seam_dark_sample_guards();
  if (mesh_mode == 3) {
    int frames = PROFILE_REPLAY_FRAMES;
    if (const char *value = hs_test::env_var("HS_REPLAY_FRAMES")) {
      const char *end = value + std::strlen(value);
      const auto parsed = std::from_chars(value, end, frames);
      if (parsed.ec != std::errc{} || parsed.ptr != end || frames <= 0) {
        HS_EXPECT(false, "HS_REPLAY_FRAMES must be a positive integer");
        return fixture.result();
      }
    }
    size_t index = 6;
    if (const char *value = hs_test::env_var("HS_REPLAY_PRESET")) {
      const char *end = value + std::strlen(value);
      const auto parsed = std::from_chars(value, end, index);
      if (parsed.ec != std::errc{} || parsed.ptr != end) {
        HS_EXPECT(false, "HS_REPLAY_PRESET must be a nonnegative integer");
        return fixture.result();
      }
    }
    float speed = 4.0f;
    if (const char *value = hs_test::env_var("HS_REPLAY_TRANS_SPEED")) {
      char *end = nullptr;
      speed = std::strtof(value, &end);
      if (end == value || *end || !std::isfinite(speed)) {
        HS_EXPECT(false, "HS_REPLAY_TRANS_SPEED must be a finite number");
        return fixture.result();
      }
    }
    replay_islamicstars_profile(index, speed, frames);
    return fixture.result();
  }
  if (mesh_mode == 2) {
    run_effect_case_hankinsolids_handoff_history();
    run_effect_case_hankinsolids_strap_luts_allocate_only_while_blending();
    measure_mesh_capture_work();
    return fixture.result();
  }
  if (mesh_mode != 0) {
    run_effect_case_hankinsolids_interlace_motion_is_seam_free();
    run_effect_case_hankinsolids_seam_copies_are_one_polygon();
    run_effect_case_hankinsolids_morph_motion_is_seam_free();
    run_effect_case_islamicstars_ripple_motion_is_seam_free();
    run_effect_case_islamicstars_seam_copies_are_one_polygon();
    run_effect_case_islamicstars_playback_motion_is_seam_free();
    return fixture.result();
  }
  if (islamic_mode) {
    run_effect_case_islamicstars_cases();
    return fixture.result();
  }

  run_ash_cloud_cases();
  run_comets_cases();
  run_displacement_field_cases();
  run_dreamballs_cases();
  run_dynamo_cases();
  run_fishbowl_cases();
  run_fork_fest_cases();
  run_galaxies_cases();
  run_gnomonic_stars_cases();
  run_hopf_cases();
  run_mesh_effect_cases();
  run_mesh_feedback_cases();
  run_mobiusrings_cases();
  run_petal_flow_cases();
  run_placed_ring_field_cases();
  run_raymarch_cases();
  run_reaction_diffusion_bz_cases();
  run_reaction_diffusion_gs_cases();
  run_ring_spin_cases();
  run_rings_cases();
  run_roster_cases();
  run_shapeshifter_cases();
  run_spherical_harmonics_effect_cases();

  if (!effects_full_suite())
    std::printf("  [TIER] full effects cases omitted; set HS_EFFECTS_FULL=1\n");

  return fixture.result();
}

} // namespace effects_tests
} // namespace hs_test
