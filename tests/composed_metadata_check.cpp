/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Compile-time checks for composed-effect metadata and modulation.
 */
#include "core/render/pullback/composed_effect.h"

static_assert(
    Pullback::ComposedDetail::PathTracked<Pullback::Warp::CurlFlow<
        Pullback::WarpProvider<void, "warp", Pullback::CurlFlowParams, true>,
        math::NoiseBasis::SIMPLEX, void>>::value);
static_assert(
    !Pullback::ComposedDetail::PathTracked<Pullback::Warp::CurlFlow<
        Pullback::WarpProvider<void, "warp", Pullback::CurlFlowParams, false>,
        math::NoiseBasis::SIMPLEX, void>>::value);

/// Unsupported coverage policy for the negative metadata check.
struct UnknownCoverage {};
/// Pipeline specification for metadata extraction checks.
struct MetadataSpec : Pullback::Spec {
#ifdef HS_METADATA_REDUNDANT_SCALAR
  /// Redundant hue setting for the negative metadata check.
  static constexpr auto HUE = 0;
#endif
  /** @brief Pipeline whose metadata is checked.
   * @tparam B Pipeline binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, void,
      Pullback::Stage::Placed<
          Pullback::CodeEmission::INLINE_ONLY,
          Pullback::Stage::Lens<Pullback::Lens::Glitch>,
          Pullback::Stage::Placed<
              Pullback::CodeEmission::OUT_OF_LINE_FLASH,
              Pullback::Stage::Displace<
                  Pullback::Surface::PeriodicRipple<Pullback::SurfaceProvider<
                      B, Pullback::PeriodicRippleParams, false>>>,
#ifdef HS_METADATA_MISSING_PROJECT
              void
#else
              Pullback::Stage::Project<Pullback::Projection::Equirectangular<
                  Pullback::ProjectionProvider<B>>>
#endif
              >>,
      Pullback::Stage::Sample<Pullback::Source::Grid<Pullback::SourceProvider<
                                  B, Pullback::GridSourceParams>>,
                              Pullback::Weight::Projection,
#ifdef HS_METADATA_UNKNOWN_COVERAGE
                              UnknownCoverage>,
#else
                              Pullback::ProjectionCoverage::WeightSquared>,
#endif
      Pullback::Stage::Transfer<Pullback::Transfer::IsoContour<
          Pullback::ValueProvider<B, Pullback::IsoValueParams>>>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::BELL>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE,
              Pattern::Evaluation::DIRECT>>>
#ifdef HS_METADATA_UNTRACKED_DISPLACEMENT
      ,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "displacement", Pattern::SourceKind::DISPLACEMENT,
              Pattern::Evaluation::DIRECT>>>
#endif
      >;
};
/// Metadata extracted from the test pipeline.
using Metadata = Pullback::MetadataFor<MetadataSpec>;
static_assert(sizeof(Metadata) > 0);
#if !defined(HS_METADATA_UNKNOWN_COVERAGE) &&                                  \
    !defined(HS_METADATA_MISSING_PROJECT)
static_assert(Metadata::PROJECTION ==
              Pullback::ProjectionKind::EQUIRECTANGULAR);
static_assert(Metadata::COVERAGE ==
              Pullback::ProjectionCoverageMode::WEIGHT_SQUARED);
static_assert(Metadata::TRANSFER == Pullback::TransferKind::ISO_CONTOUR);
static_assert(Metadata::FIELD_COVERAGE == Pullback::FieldCoverageKind::NONE);
static_assert(Metadata::SURFACE_PLACEMENT ==
              Pullback::SurfacePlacement::AFTER_LENS);
static_assert(std::is_same_v<Metadata::LensPolicy, Pullback::Lens::Glitch>);
static_assert(Metadata::BRIGHTNESS ==
              Pullback::Color::BrightnessEnvelope::BELL);
static_assert(!Metadata::PATH_TRACKED);
/// Effect instantiation for metadata checks.
struct MetadataEffect
    : Pullback::ComposedEffect<8, 8, MetadataEffect, MetadataSpec,
                               Control::HookOwnership::INHERITED> {};
static_assert(sizeof(MetadataEffect) > 0);

/// Pipeline specification for the preset modulation bank.
struct ModulationBankSpec : MetadataSpec {};
/// Two-preset effect for modulation compatibility checks.
struct ModulationBankEffect
    : Pullback::ComposedEffect<8, 8, ModulationBankEffect, ModulationBankSpec,
                               Control::HookOwnership::INHERITED> {
  /// Schema version for the test parameters.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /// Number of frames before advancing a preset.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /// Test presets with different modulation amounts.
  static constexpr auto PRESETS = [] {
    std::array<PresetEntry<Params>, 2> rows{};
    auto &config = rows[1].params.template get<"modulation">().modulation;
#ifdef HS_METADATA_MODULATION_SOURCE_CHANGE
    config.source = Pattern::SourceKind::SPHERE_SMOOTH_GRID;
#endif
#ifdef HS_METADATA_MODULATION_MECHANIC_CHANGE
    config.mechanic.kind = ColorModulation::Mechanic::OPACITY;
#endif
    config.mechanic.amount = 0.5f;
    return rows;
  }();
};

/// Instantiates initialization for the test modulation bank.
void check_modulation_bank() {
  ModulationBankEffect effect;
  effect.init();
}

#ifdef HS_METADATA_PALETTE_CHANGE
/// Pipeline specification for the preset palette bank.
struct PaletteBankSpec : Pullback::Spec {
  /** @brief Pipeline colored by an authored palette.
   * @tparam B Pipeline binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B,
      Pullback::Stage::Project<Pullback::Projection::Equirectangular<
          Pullback::ProjectionProvider<B>>>,
      Pullback::Stage::Sample<Pullback::Source::Grid<Pullback::SourceProvider<
                                  B, Pullback::GridSourceParams>>,
                              Pullback::Weight::Projection,
                              Pullback::ProjectionCoverage::WeightSquared>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::AuthoredColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>>;
};
/// Two-preset effect for palette crossfade checks.
struct PaletteBankEffect
    : Pullback::ComposedEffect<8, 8, PaletteBankEffect, PaletteBankSpec,
                               Control::HookOwnership::INHERITED> {
  /// Schema version for the test parameters.
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /// Number of frames before advancing a preset.
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /// Test presets joined by a crossfade between palette types.
  static constexpr auto PRESETS = [] {
    std::array<PresetEntry<Params>, 2> rows{};
    auto &color = rows[1].params.template get<"color">();
    color.palette_type = static_cast<uint8_t>(AuthoredPaletteType::PROCEDURAL);
    for (auto &row : rows)
      row.segue = Segue::Preset::Lerp{24, math::ease_in_out_sin};
    return rows;
  }();
};

/// Instantiates initialization for the test palette bank.
void check_palette_bank() {
  PaletteBankEffect effect;
  effect.init();
}
#endif
#endif
