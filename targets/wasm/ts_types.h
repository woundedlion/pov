/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file ts_types.h
 * @brief Typed JavaScript payloads registered for emitted Embind declarations.
 */
#pragma once
#include <emscripten/bind.h>

#define HS_TS_PAYLOAD(Name)                                                    \
  /** @brief Distinct JavaScript payload identity for TypeScript emission. */  \
  struct Name : emscripten::val {                                              \
    /** @brief Borrows the existing JavaScript payload. */                     \
    Name(const emscripten::val &value) : emscripten::val(value) {}             \
  };

HS_TS_PAYLOAD(PixelsValue)
HS_TS_PAYLOAD(ParameterValuesValue)
HS_TS_PAYLOAD(PresetIdsValue)
HS_TS_PAYLOAD(DefinitionsValue)
HS_TS_PAYLOAD(ParameterAdvisoriesValue)
HS_TS_PAYLOAD(ParameterRangesValue)
HS_TS_PAYLOAD(DocumentDefinitionsValue)
HS_TS_PAYLOAD(ArenaMetricsValue)
HS_TS_PAYLOAD(SizesValue)
HS_TS_PAYLOAD(ResolutionsValue)
HS_TS_PAYLOAD(MeshVerticesValue)
HS_TS_PAYLOAD(MeshFacesValue)
HS_TS_PAYLOAD(MeshClassificationValue)
HS_TS_PAYLOAD(SolidRegistryValue)
HS_TS_PAYLOAD(SolidRecipeValue)
HS_TS_PAYLOAD(OpNamesValue)
HS_TS_PAYLOAD(MeshBoundsValue)
HS_TS_PAYLOAD(MeshArenaMetricsValue)
HS_TS_PAYLOAD(PaletteResultValue)
HS_TS_PAYLOAD(PalettePresetsValue)
HS_TS_PAYLOAD(ObjectValue)
HS_TS_PAYLOAD(SnapshotValue)
HS_TS_PAYLOAD(SnapshotInputValue)
HS_TS_PAYLOAD(ChainEntriesValue)
HS_TS_PAYLOAD(ProgramValue)
HS_TS_PAYLOAD(ParameterWritesValue)
HS_TS_PAYLOAD(TransitionParameterWritesValue)
HS_TS_PAYLOAD(SourceMorphPreviewValue)
HS_TS_PAYLOAD(NullableSourceMorphPreviewValue)
HS_TS_PAYLOAD(ModulationMorphsPreviewValue)
HS_TS_PAYLOAD(PaletteMorphPreviewValue)
HS_TS_PAYLOAD(NullablePaletteMorphPreviewValue)
HS_TS_PAYLOAD(DeparturePreviewValue)
HS_TS_PAYLOAD(ChainResultValue)
HS_TS_PAYLOAD(XYZValue)
HS_TS_PAYLOAD(RGBValue)
HS_TS_PAYLOAD(LabValue)
HS_TS_PAYLOAD(ProceduralPalettesValue)
HS_TS_PAYLOAD(EffectIdentitiesValue)
HS_TS_PAYLOAD(BranchGrowthStatsValue)
HS_TS_PAYLOAD(NullableBranchGrowthStatsValue)
HS_TS_PAYLOAD(Float32ViewValue)

#undef HS_TS_PAYLOAD

/** @brief Registers structured payload types for TypeScript emission. */
inline void bind_ts_types() {
  emscripten::register_type<PixelsValue>("PixelsValue", R"(Uint16Array)");
  emscripten::register_type<ParameterValuesValue>("ParameterValuesValue",
                                                  R"(Float32Array)");
  emscripten::register_type<PresetIdsValue>("PresetIdsValue", R"(string[])");
  emscripten::register_type<DefinitionsValue>(
      "DefinitionsValue",
      R"(import("./engine_types.js").ParameterDefinition[])");
  emscripten::register_type<ParameterAdvisoriesValue>(
      "ParameterAdvisoriesValue",
      R"(import("./engine_types.js").ParameterAdvisory[])");
  emscripten::register_type<DocumentDefinitionsValue>(
      "DocumentDefinitionsValue",
      R"({resource: string; id: string; value: number | string; readonly: boolean; reason: "active-source" | "inactive-source" | "inactive-variant" | "fixed-topology"}[])");
  emscripten::register_type<ArenaMetricsValue>(
      "ArenaMetricsValue", R"(import("./engine_types.js").ArenaMetrics)");
  emscripten::register_type<SizesValue>("SizesValue",
                                        R"(Record<string, number>)");
  emscripten::register_type<ResolutionsValue>("ResolutionsValue",
                                              R"([number, number][])");
  emscripten::register_type<MeshVerticesValue>("MeshVerticesValue",
                                               R"(Float32Array | null)");
  emscripten::register_type<MeshFacesValue>(
      "MeshFacesValue", R"(import("./engine_types.js").MeshFaces | null)");
  emscripten::register_type<MeshClassificationValue>("MeshClassificationValue",
                                                     R"(Int32Array | null)");
  emscripten::register_type<SolidRegistryValue>(
      "SolidRegistryValue",
      R"(import("./engine_types.js").SolidRegistryEntry[])");
  emscripten::register_type<SolidRecipeValue>(
      "SolidRecipeValue", R"(import("./engine_types.js").SolidRecipe | null)");
  emscripten::register_type<OpNamesValue>("OpNamesValue", R"(string[])");
  emscripten::register_type<MeshBoundsValue>(
      "MeshBoundsValue",
      R"({max_v: number; v_name: string; max_f: number; f_name: string; max_i: number; i_name: string} | null)");
  emscripten::register_type<MeshArenaMetricsValue>(
      "MeshArenaMetricsValue",
      R"(import("./engine_types.js").MeshArenaMetrics)");
  emscripten::register_type<PaletteResultValue>(
      "PaletteResultValue",
      R"(import("./engine_types.js").PaletteCompileResult)");
  emscripten::register_type<PalettePresetsValue>(
      "PalettePresetsValue",
      R"(import("./engine_types.js").PaletteEffectPreset[])");
  emscripten::register_type<ObjectValue>("ObjectValue", R"(object)");
  emscripten::register_type<SnapshotValue>(
      "SnapshotValue", R"(import("./engine_types.js").ChainSnapshot | null)");
  emscripten::register_type<SnapshotInputValue>(
      "SnapshotInputValue", R"(import("./engine_types.js").ChainSnapshot)");
  emscripten::register_type<ChainEntriesValue>(
      "ChainEntriesValue", R"({instance: string; operator: string}[])");
  emscripten::register_type<ProgramValue>(
      "ProgramValue", R"({instance: string; operator: string}[] | null)");
  emscripten::register_type<ParameterWritesValue>(
      "ParameterWritesValue", R"({name: string; value: number}[])");
  emscripten::register_type<TransitionParameterWritesValue>(
      "TransitionParameterWritesValue",
      R"({name: string; value: number | {from: number; to: number; mix: number}}[])");
  emscripten::register_type<SourceMorphPreviewValue>(
      "SourceMorphPreviewValue",
      R"({instance: string; from: Record<string, number>; to: Record<string, number>; evaluation: number; duration: number; easing: 'LINEAR' | 'EASE_IN_SIN' | 'EASE_OUT_SIN' | 'EASE_IN_OUT_SIN' | 'EASE_IN_CUBIC' | 'EASE_OUT_CUBIC' | 'EASE_IN_OUT_CUBIC' | 'EASE_IN_CIRC' | 'EASE_OUT_CIRC' | 'EASE_OUT_EXPO' | 'EASE_OUT_ELASTIC'; snap?: boolean})");
  emscripten::register_type<NullableSourceMorphPreviewValue>(
      "NullableSourceMorphPreviewValue", R"(SourceMorphPreviewValue | null)");
  emscripten::register_type<ModulationMorphsPreviewValue>(
      "ModulationMorphsPreviewValue",
      R"({instance: string; from: Record<string, number>; to: Record<string, number>; mix: number; snap?: boolean}[])");
  emscripten::register_type<PaletteMorphPreviewValue>(
      "PaletteMorphPreviewValue",
      R"({instance: string; from: Record<string, number>; to: Record<string, number>; mix: number; snap?: boolean})");
  emscripten::register_type<NullablePaletteMorphPreviewValue>(
      "NullablePaletteMorphPreviewValue", R"(PaletteMorphPreviewValue | null)");
  emscripten::register_type<DeparturePreviewValue>(
      "DeparturePreviewValue",
      R"({segue: string; from: string; to: string; freeze_outgoing: boolean; adopted: boolean; duration: number; evaluation: number; opacity: number; height_scale: number; noise?: number; viscosity?: number; dither?: number; antialias?: number; easing?: 'LINEAR' | 'EASE_IN_SIN' | 'EASE_OUT_SIN' | 'EASE_IN_OUT_SIN' | 'EASE_IN_CUBIC' | 'EASE_OUT_CUBIC' | 'EASE_IN_OUT_CUBIC' | 'EASE_IN_CIRC' | 'EASE_OUT_CIRC' | 'EASE_OUT_EXPO' | 'EASE_OUT_ELASTIC'; hold?: boolean})");
  emscripten::register_type<ParameterRangesValue>(
      "ParameterRangesValue", R"({name: string; min: number; max: number}[])");
  emscripten::register_type<ChainResultValue>(
      "ChainResultValue",
      R"({status: import("./engine_types.js").EnumValue; code: string; entryIndex: number})");
  emscripten::register_type<XYZValue>("XYZValue",
                                      R"({x: number; y: number; z: number})");
  emscripten::register_type<RGBValue>("RGBValue",
                                      R"({r: number; g: number; b: number})");
  emscripten::register_type<LabValue>("LabValue",
                                      R"({L: number; a: number; b: number})");
  emscripten::register_type<ProceduralPalettesValue>(
      "ProceduralPalettesValue",
      R"({name: string; a: [number,number,number]; b: [number,number,number]; c: [number,number,number]; d: [number,number,number]}[])");
  emscripten::register_type<EffectIdentitiesValue>(
      "EffectIdentitiesValue", R"({id: string; display_name: string}[])");
  emscripten::register_type<BranchGrowthStatsValue>(
      "BranchGrowthStatsValue",
      R"({activeTips: number; growingChains: number; scheduledChains: number; liveBlocks: number; liveRuns: number; liveNodes: number; poolBytes: number; peakPoolBytes: number; droppedSpawns: number; droppedForks: number; droppedEvents: number; compactions: number; noiseEvals: number; maxGeneration: number; simTimeSec: number; noisePhase: number})");
  emscripten::register_type<NullableBranchGrowthStatsValue>(
      "NullableBranchGrowthStatsValue", R"(BranchGrowthStatsValue | null)");
  emscripten::register_type<Float32ViewValue>("Float32ViewValue",
                                              R"(Float32Array)");
}
