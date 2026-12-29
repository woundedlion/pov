/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file default_chain_mirror.h
 * @brief Template reference for the default shader chain. */

#include "tests/shader_chain_fixture.h"

namespace hs_test::shader_chain_tests {

/// Default chain parameters and clocks at a single frame.
struct MirrorFrame {
  /// Inverse camera rotation.
  math::Quaternion camera_conjugate;
  /// Inverse projection frame rotation.
  math::Quaternion projection_conjugate;
  /// Stereographic projection controls.
  In::Op::ProjectChainParams projection;
  /// Grid source and sampling controls.
  In::Op::GridSampleParams sample;
  /// Generated palette controls.
  In::Op::GeneratedPaletteParams color;
  /// Primary grid phase.
  float source_primary = 0.0f;
  /// Secondary grid phase.
  float source_secondary = 0.0f;
  /// Grid rotation angle.
  float source_angle = 0.0f;
  /// Palette phase oscillator position.
  float oscillation_phase = 0.0f;
  /// Active baked palette.
  const BakedPalette *palette = nullptr;
  /// Optional hue rotation table.
  const Pixel *hue_rotation_lut = nullptr;
  /// Gamut mask for hue rotation.
  const HueRotationGamutMask *hue_rotation_gamut = nullptr;
};

/// Binding for the default chain reference.
struct MirrorBinding {
  /// Shared reference frame.
  using FrameState = MirrorFrame;
  /// Uninstrumented reference stages.
  using Instrumentation = PB::NoInstrumentation;
};

/// Camera rotation provider.
struct MirrorCamera {
  /// Reference stage binding.
  using Binding = MirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = MirrorFrame;
  /// @param frame Reference frame.
  /// @return Inverse camera rotation.
  static const math::Quaternion &conjugate(const MirrorFrame &frame) {
    return frame.camera_conjugate;
  }
};

/// Stereographic projection provider.
struct MirrorProjection {
  /// Reference stage binding.
  using Binding = MirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = MirrorFrame;
  /// @param frame Reference frame.
  /// @return Inverse projection frame rotation.
  static const math::Quaternion &conjugate(const MirrorFrame &frame) {
    return frame.projection_conjugate;
  }
  /// @param frame Reference frame.
  /// @return Projection fade near the singularity.
  static float singularity_fade(const MirrorFrame &frame) {
    return frame.projection.singularity_fade;
  }
};

/// Grid source provider.
struct MirrorSource {
  /// Reference stage binding.
  using Binding = MirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = MirrorFrame;
  /// @param frame Reference frame.
  /// @return Grid parameters.
  static const PB::Source::GridSourceParams &params(const MirrorFrame &frame) {
    return frame.sample;
  }
  /// @param frame Reference frame.
  /// @return Grid phases prepared for sampling.
  static Pattern::PreparedSource prepare(const MirrorFrame &frame) {
    return Pattern::prepare_phases(frame.source_primary, frame.source_secondary,
                                   frame.source_angle);
  }
};

/// Grid edge weighting provider.
struct MirrorValue {
  /// Reference stage binding.
  using Binding = MirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = MirrorFrame;
  /// @param frame Reference frame.
  /// @return Grid edge width.
  static float edge_width(const MirrorFrame &frame) {
    return frame.sample.edge_width;
  }
};

/// @brief Generated palette provider.
/// @tparam BrightV Brightness envelope applied to the sampled value.
template <PB::Color::BrightnessEnvelope BrightV> struct MirrorColor {
  /// Reference stage binding.
  using Binding = MirrorBinding;
  /// Frame supplying the stage parameters.
  using FrameState = MirrorFrame;
  /// @param frame Reference frame.
  /// @return Weights selecting a single palette mapping.
  static PB::Color::PaletteMappingWeights
  mapping_weights(const MirrorFrame &frame) {
    return PB::Color::PaletteMappingWeights::single(
        static_cast<PB::Color::PaletteMapping>(frame.color.mapping_mode));
  }
  /// @param frame Reference frame.
  /// @return Palette mapping frequency.
  static float mapping_frequency(const MirrorFrame &frame) {
    return frame.color.mapping_frequency;
  }
  /// @param frame Reference frame.
  /// @return Palette mapping phase.
  static float mapping_phase(const MirrorFrame &frame) {
    return frame.color.mapping_phase;
  }
  /// @param frame Reference frame.
  /// @return Gap width in the palette mapping.
  static float mapping_gap(const MirrorFrame &frame) {
    return frame.color.mapping_gap;
  }
  /// @param frame Reference frame.
  /// @return Gap handling mode.
  static PB::Color::PaletteGapMode mapping_gap_mode(const MirrorFrame &frame) {
    return static_cast<PB::Color::PaletteGapMode>(frame.color.mapping_gap_mode);
  }
  /// @param frame Reference frame.
  /// @return Gap transition profile.
  static PB::Color::PaletteGapProfile
  mapping_gap_profile(const MirrorFrame &frame) {
    return static_cast<PB::Color::PaletteGapProfile>(
        frame.color.mapping_gap_profile);
  }
  /// @param frame Reference frame.
  /// @return Palette phase oscillation amplitude.
  static float oscillation_depth(const MirrorFrame &frame) {
    return frame.color.phase_oscillation_depth;
  }
  /// @param frame Reference frame.
  /// @return Palette oscillator phase.
  static float oscillation_phase(const MirrorFrame &frame) {
    return frame.oscillation_phase;
  }
  /// @param frame Reference frame.
  /// @return Selected baked palette.
  static const BakedPalette &palette(const MirrorFrame &frame) {
    return *frame.palette;
  }
  /// @param frame Reference frame.
  /// @return Hue rotation table view with its gamut mask.
  static PB::Color::HueRotationLutView hue_rotation(const MirrorFrame &frame) {
    return {frame.hue_rotation_lut, frame.hue_rotation_lut != nullptr, nullptr,
            frame.hue_rotation_gamut};
  }
  /// @return The template's brightness envelope.
  static PB::Color::BrightnessEnvelope
  brightness_envelope(const MirrorFrame &) {
    return BrightV;
  }
  /// @param frame Reference frame.
  /// @return Lower brightness endpoint.
  static float brightness_bottom(const MirrorFrame &frame) {
    return frame.color.brightness_bottom;
  }
  /// @param frame Reference frame.
  /// @return Upper brightness endpoint.
  static float brightness_top(const MirrorFrame &frame) {
    return frame.color.brightness_top;
  }
  /// @param frame Reference frame.
  /// @return Low opacity endpoint.
  static float opacity_low(const MirrorFrame &frame) {
    return frame.color.opacity_low;
  }
  /// @param frame Reference frame.
  /// @return High opacity endpoint.
  static float opacity_high(const MirrorFrame &frame) {
    return frame.color.opacity_high;
  }
};

/// Default chain with selectable weighting, coverage and brightness.
template <typename WeightP, typename CoverageP,
          PB::Color::BrightnessEnvelope BrightV>
using MirrorPipeline = PB::Pipeline<
    MirrorBinding, PB::Stage::Rotate<MirrorCamera>,
    PB::Stage::Project<PB::Projection::Stereographic<MirrorProjection>>,
    PB::Stage::Sample<PB::Source::Grid<MirrorSource>, WeightP, CoverageP>,
    PB::Stage::Colorize<PB::Color::GeneratedPalette<MirrorColor<BrightV>>>>;

/// @param program Compiled default chain.
/// @param ctx Frame resources.
/// @return Reference frame populated from the program's parameters and state.
inline MirrorFrame mirror_from(In::ChainProgram &program,
                               const In::FrameContext &ctx) {
  MirrorFrame frame;
  const auto &camera = state_as<In::Op::SpatialWalkState>(program, 0);
  const auto &projection = state_as<In::Op::SpatialWalkState>(program, 1);
  const auto &source = state_as<In::Op::SourceClockState>(program, 2);
  const auto &clock = state_as<In::Op::ColorClockState>(program, 3);
  frame.camera_conjugate =
      (math::make_rotation(math::Y_AXIS, camera.spin_phase) * camera.wander)
          .conjugate();
  frame.projection_conjugate = projection_frame_conjugate(projection, false);
  frame.projection = param_as<In::Op::ProjectChainParams>(program, 1);
  frame.sample = param_as<In::Op::GridSampleParams>(program, 2);
  frame.color = param_as<In::Op::GeneratedPaletteParams>(program, 3);
  frame.source_primary = source.primary;
  frame.source_secondary = source.secondary;
  frame.source_angle = source.angle;
  frame.oscillation_phase = clock.oscillation_phase;
  frame.palette = ctx.palettes[frame.color.palette_mode];
  frame.hue_rotation_lut = ctx.hue_rotation_lut;
  frame.hue_rotation_gamut = ctx.hue_rotation_gamut;
  return frame;
}

/// @brief Checks bitwise color parity across a live view sweep.
/// @tparam Pipe Reference pipeline.
/// @param program Prepared interpreter.
/// @param ctx Interpreter resources.
/// @param mirror Matching reference frame.
template <typename Pipe>
void expect_frame_parity(In::ChainProgram &program, const In::FrameContext &ctx,
                         const MirrorFrame &mirror) {
  const typename Pipe::Frame reference_frame = Pipe::prepare(mirror);
  int view_index = 0;
  int live = 0;
  for (const math::Vector &view : sweep_views()) {
    HS_CONTEXT("view", view_index++);
    const Color4 erased = program.evaluate(view, ctx);
    const Color4 reference = Pipe::shade(view, reference_frame);
    HS_EXPECT_TRUE(color4_identical(erased, reference));
    live += carrier_live(erased) ? 1 : 0;
  }
  expect_live_sweep(live);
}

/// @brief Compares the default program with its template pipeline.
/// @tparam WeightP Grid weighting policy.
/// @tparam CoverageP Grid coverage policy.
/// @tparam BrightV Palette brightness envelope.
/// @param program Compiled default chain.
/// @param ctx Resources shared by both evaluations.
template <typename WeightP, typename CoverageP,
          PB::Color::BrightnessEnvelope BrightV>
void expect_parity(In::ChainProgram &program, const In::FrameContext &ctx) {
  program.prepare(ctx);
  expect_frame_parity<MirrorPipeline<WeightP, CoverageP, BrightV>>(
      program, ctx, mirror_from(program, ctx));
}

/// @brief Compiles and advances the default chain.
/// @param program Destination interpreter.
/// @param frames Number of advances.
/// @param set Parameter values. The maximum mapping gap is capped at one.
/// @return Whether compilation succeeded.
inline bool arm_default_chain(In::ChainProgram &program, int frames,
                              ValueSet set) {
  if (!arm_chain<In::Op::RotateChainParams, In::Op::ProjectChainParams,
                 In::Op::GridSampleParams, In::Op::GeneratedPaletteParams>(
          program, DEFAULT_CHAIN, frames, set))
    return false;
  if (set == ValueSet::MAXIMUMS)
    param_as<In::Op::GeneratedPaletteParams>(program, 3).mapping_gap = 1.0f;
  return true;
}

/// @param program Prepared default chain.
/// @param ctx Frame resources.
/// @param view Seed direction.
/// @return Plane sample after the camera and projection stages.
inline PB::PlaneSample projected_input(In::ChainProgram &program,
                                       const In::FrameContext &ctx,
                                       const math::Vector &view) {
  const PB::SphereSample rotated = run_entry<PB::SphereSample>(
      program, ctx, 0, PB::SphereSample{view, 0.0f});
  return run_entry<PB::PlaneSample>(program, ctx, 1, rotated);
}

} // namespace hs_test::shader_chain_tests
