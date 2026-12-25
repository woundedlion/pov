/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file solids.h
 * @brief The Platonic, Archimedean, Catalan and Islamic star-pattern solid
 *        registries: the authored Recipes (mesh/recipe_types.h holds
 *        the model they are written in), the registry tables and the
 *        name/index lookups over them.
 */

#include "core/mesh/solid_generators.h"

#include <array>
#include "core/math/geometry.h"
#include "core/mesh/mesh.h"
#include "core/mesh/recipe_types.h"
#include "core/mesh/relax_bakes_generated.h"
#include <cmath>
#include <string_view>
#include <span>

namespace Solids {

/**
 * @brief Solids-page family tag: COMPLEX exactly on islamic_registry, SIMPLE
 * elsewhere.
 */
enum class Category { SIMPLE, COMPLEX };

/**
 * @brief One named solid in a registry.
 */
struct Entry {
  const char *name; /**< Registry key / display name. */
  PolyMesh (*generate)(
      Arena &a, Arena &b); /**< Generator building into arena pair (a, b). */
  Category
      category; /**< Solids-page family tag; COMPLEX on islamic_registry, SIMPLE elsewhere. */
  const Recipe *recipe =
      nullptr; /**< Authored construction chain; null = none. */
};

/**
 * @brief Registry of the Platonic and the 13 Archimedean solids.
 * @details Ordered Platonic (0-4) then Archimedean (5-17).
 */
inline constexpr Entry simple_registry[] = {

    // Platonic
    {"tetrahedron", Platonic::tetrahedron, Category::SIMPLE},
    {"cube", Platonic::cube, Category::SIMPLE},
    {"octahedron", Platonic::octahedron, Category::SIMPLE},
    {"dodecahedron", Platonic::dodecahedron, Category::SIMPLE},
    {"icosahedron", Platonic::icosahedron, Category::SIMPLE},

    // Archimedean
    {"truncatedTetrahedron", Archimedean::truncated_tetrahedron,
     Category::SIMPLE},
    {"cuboctahedron", Archimedean::cuboctahedron, Category::SIMPLE},
    {"truncatedCube", Archimedean::truncated_cube, Category::SIMPLE},
    {"truncatedOctahedron", Archimedean::truncated_octahedron,
     Category::SIMPLE},
    {"rhombicuboctahedron", Archimedean::rhombicuboctahedron, Category::SIMPLE},
    {"truncatedCuboctahedron", Archimedean::truncated_cuboctahedron,
     Category::SIMPLE},
    {"snubCube", Archimedean::snub_cube, Category::SIMPLE},
    {"icosidodecahedron", Archimedean::icosidodecahedron, Category::SIMPLE},
    {"truncatedDodecahedron", Archimedean::truncated_dodecahedron,
     Category::SIMPLE},
    {"truncatedIcosahedron", Archimedean::truncated_icosahedron,
     Category::SIMPLE},
    {"rhombicosidodecahedron", Archimedean::rhombicosidodecahedron,
     Category::SIMPLE},
    {"truncatedIcosidodecahedron", Archimedean::truncated_icosidodecahedron,
     Category::SIMPLE},
    {"snubDodecahedron", Archimedean::snub_dodecahedron, Category::SIMPLE}};

/**
 * @brief Registry of Catalan solids (duals of the Archimedean solids).
 */
inline constexpr Entry catalan_registry[] = {
    // Catalan
    {"triakisTetrahedron", Catalan::triakis_tetrahedron, Category::SIMPLE},
    {"rhombicDodecahedron", Catalan::rhombic_dodecahedron, Category::SIMPLE},
    {"triakisOctahedron", Catalan::triakis_octahedron, Category::SIMPLE},
    {"tetrakisHexahedron", Catalan::tetrakis_hexahedron, Category::SIMPLE},
    {"deltoidalIcositetrahedron", Catalan::deltoidal_icositetrahedron,
     Category::SIMPLE},
    {"disdyakisDodecahedron", Catalan::disdyakis_dodecahedron,
     Category::SIMPLE},
    {"pentagonalIcositetrahedron", Catalan::pentagonal_icositetrahedron,
     Category::SIMPLE},
    {"rhombicTriacontahedron", Catalan::rhombic_triacontahedron,
     Category::SIMPLE},
    {"triakisIcosahedron", Catalan::triakis_icosahedron, Category::SIMPLE},
    {"pentakisDodecahedron", Catalan::pentakis_dodecahedron, Category::SIMPLE},
    {"deltoidalHexecontahedron", Catalan::deltoidal_hexecontahedron,
     Category::SIMPLE},
    {"disdyakisTriacontahedron", Catalan::disdyakis_triacontahedron,
     Category::SIMPLE},
    {"pentagonalHexecontahedron", Catalan::pentagonal_hexecontahedron,
     Category::SIMPLE}};

// Recipe seed identities in simple_registry order.
/// simple_registry index of the octahedron seed.
inline constexpr uint8_t SEED_OCTAHEDRON =
    static_cast<uint8_t>(BaseMesh::OCTAHEDRON);
/// simple_registry index of the dodecahedron seed.
inline constexpr uint8_t SEED_DODECAHEDRON =
    static_cast<uint8_t>(BaseMesh::DODECAHEDRON);
/// simple_registry index of the icosahedron seed.
inline constexpr uint8_t SEED_ICOSAHEDRON =
    static_cast<uint8_t>(BaseMesh::ICOSAHEDRON);
/// simple_registry index of the truncated cube seed.
inline constexpr uint8_t SEED_TRUNCATED_CUBE =
    static_cast<uint8_t>(BaseMesh::TRUNCATED_CUBE);
/// simple_registry index of the truncated octahedron seed.
inline constexpr uint8_t SEED_TRUNCATED_OCTAHEDRON =
    static_cast<uint8_t>(BaseMesh::TRUNCATED_OCTAHEDRON);
/// simple_registry index of the rhombicuboctahedron seed.
inline constexpr uint8_t SEED_RHOMBICUBOCTAHEDRON =
    static_cast<uint8_t>(BaseMesh::RHOMBICUBOCTAHEDRON);
/// simple_registry index of the icosidodecahedron seed.
inline constexpr uint8_t SEED_ICOSIDODECAHEDRON =
    static_cast<uint8_t>(BaseMesh::ICOSIDODECAHEDRON);
/// simple_registry index of the truncated icosahedron seed.
inline constexpr uint8_t SEED_TRUNCATED_ICOSAHEDRON =
    static_cast<uint8_t>(BaseMesh::TRUNCATED_ICOSAHEDRON);
/// simple_registry index of the truncated icosidodecahedron seed.
inline constexpr uint8_t SEED_TRUNCATED_ICOSIDODECAHEDRON =
    static_cast<uint8_t>(BaseMesh::TRUNCATED_ICOSIDODECAHEDRON);
/// simple_registry index of the snub dodecahedron seed.
inline constexpr uint8_t SEED_SNUB_DODECAHEDRON =
    static_cast<uint8_t>(BaseMesh::SNUB_DODECAHEDRON);

/** Step table for dodecahedron_hk62_ambo_hk62. */
inline constexpr OpStep DODECAHEDRON_HK62_AMBO_HK62_STEPS[] = {
    {Op::HANKIN, 62.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::HANKIN, 62.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for dodecahedron_hk62_ambo_hk62. */
inline constexpr Recipe DODECAHEDRON_HK62_AMBO_HK62_RECIPE =
    make_recipe(BaseMesh::DODECAHEDRON, DODECAHEDRON_HK62_AMBO_HK62_STEPS);

/** Step table for octahedron_hk17_ambo_hk73. */
inline constexpr OpStep OCTAHEDRON_HK17_AMBO_HK73_STEPS[] = {
    {Op::HANKIN, 17.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::HANKIN, 73.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for octahedron_hk17_ambo_hk73. */
inline constexpr Recipe OCTAHEDRON_HK17_AMBO_HK73_RECIPE =
    make_recipe(BaseMesh::OCTAHEDRON, OCTAHEDRON_HK17_AMBO_HK73_STEPS);

/** Step table for octahedron_hk34_ambo_hk72. */
inline constexpr OpStep OCTAHEDRON_HK34_AMBO_HK72_STEPS[] = {
    {Op::HANKIN, 34.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::HANKIN, 72.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for octahedron_hk34_ambo_hk72. */
inline constexpr Recipe OCTAHEDRON_HK34_AMBO_HK72_RECIPE =
    make_recipe(BaseMesh::OCTAHEDRON, OCTAHEDRON_HK34_AMBO_HK72_STEPS);

/** Step table for dodecahedron_hk54_ambo_hk72. */
inline constexpr OpStep DODECAHEDRON_HK54_AMBO_HK72_STEPS[] = {
    {Op::HANKIN, 54.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::HANKIN, 72.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for dodecahedron_hk54_ambo_hk72. */
inline constexpr Recipe DODECAHEDRON_HK54_AMBO_HK72_RECIPE =
    make_recipe(BaseMesh::DODECAHEDRON, DODECAHEDRON_HK54_AMBO_HK72_STEPS);

/** Step table for icosahedron_ambo_truncate033_hankin59. */
inline constexpr OpStep ICOSAHEDRON_AMBO_TRUNCATE033_HANKIN59_STEPS[] = {
    {Op::AMBO},
    {Op::TRUNCATE, 0.33f},
    {Op::HANKIN, 59.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for icosahedron_ambo_truncate033_hankin59.
 */
inline constexpr Recipe ICOSAHEDRON_AMBO_TRUNCATE033_HANKIN59_RECIPE =
    make_recipe(BaseMesh::ICOSAHEDRON,
                ICOSAHEDRON_AMBO_TRUNCATE033_HANKIN59_STEPS);

/** Step table for rhombicuboctahedron_hk63_ambo_hk63. */
inline constexpr OpStep RHOMBICUBOCTAHEDRON_HK63_AMBO_HK63_STEPS[] = {
    {Op::HANKIN, 63.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::HANKIN, 63.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for rhombicuboctahedron_hk63_ambo_hk63. */
inline constexpr Recipe RHOMBICUBOCTAHEDRON_HK63_AMBO_HK63_RECIPE = make_recipe(
    BaseMesh::RHOMBICUBOCTAHEDRON, RHOMBICUBOCTAHEDRON_HK63_AMBO_HK63_STEPS);

/** Step table for icosahedron_kis_gyro. */
inline constexpr OpStep ICOSAHEDRON_KIS_GYRO_STEPS[] = {{Op::KIS}, {Op::GYRO}};
/** Authored recipe for icosahedron_kis_gyro. */
inline constexpr Recipe ICOSAHEDRON_KIS_GYRO_RECIPE =
    make_recipe(BaseMesh::ICOSAHEDRON, ICOSAHEDRON_KIS_GYRO_STEPS);

/** Step table for dodecahedron_hk72_ambo_dual_hk20. */
inline constexpr OpStep DODECAHEDRON_HK72_AMBO_DUAL_HK20_STEPS[] = {
    {Op::HANKIN, 72.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::DUAL},
    {Op::HANKIN, 20.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for dodecahedron_hk72_ambo_dual_hk20. */
inline constexpr Recipe DODECAHEDRON_HK72_AMBO_DUAL_HK20_RECIPE =
    make_recipe(BaseMesh::DODECAHEDRON, DODECAHEDRON_HK72_AMBO_DUAL_HK20_STEPS);

/** Step table for icosidodecahedron_truncate5d_ambo_dual. */
inline constexpr OpStep ICOSIDODECAHEDRON_TRUNCATE5D_AMBO_DUAL_STEPS[] = {
    {Op::TRUNCATE, IslamicStarPatterns::TRUNCATE_T_NEAR},
    {Op::AMBO},
    {Op::DUAL}};
/** Authored recipe for icosidodecahedron_truncate5d_ambo_dual. */
inline constexpr Recipe ICOSIDODECAHEDRON_TRUNCATE5D_AMBO_DUAL_RECIPE =
    make_recipe(BaseMesh::ICOSIDODECAHEDRON,
                ICOSIDODECAHEDRON_TRUNCATE5D_AMBO_DUAL_STEPS);

/** Step table for snub_dodecahedron_truncate5d_ambo_dual. */
inline constexpr OpStep SNUB_DODECAHEDRON_TRUNCATE5D_AMBO_DUAL_STEPS[] = {
    {Op::TRUNCATE, IslamicStarPatterns::TRUNCATE_T_NEAR},
    {Op::AMBO},
    {Op::DUAL}};
/** Authored recipe for snub_dodecahedron_truncate5d_ambo_dual. */
inline constexpr Recipe SNUB_DODECAHEDRON_TRUNCATE5D_AMBO_DUAL_RECIPE =
    make_recipe(BaseMesh::SNUB_DODECAHEDRON,
                SNUB_DODECAHEDRON_TRUNCATE5D_AMBO_DUAL_STEPS);

/** Step table for dodecahedron_ambo_bevel33_relax_hk66. */
inline constexpr OpStep DODECAHEDRON_AMBO_BEVEL33_RELAX_HK66_STEPS[] = {
    {Op::AMBO},
    {Op::BEVEL, 0.33f},
    {.op = Op::RELAX, .bake = &RelaxBakes::dodecahedron_ambo_bevel33_converged},
    {Op::HANKIN, 66.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for dodecahedron_ambo_bevel33_relax_hk66. */
inline constexpr Recipe DODECAHEDRON_AMBO_BEVEL33_RELAX_HK66_RECIPE =
    make_recipe(BaseMesh::DODECAHEDRON,
                DODECAHEDRON_AMBO_BEVEL33_RELAX_HK66_STEPS);

/** Step table for truncated_icosahedron_hk58_chamfer63. */
inline constexpr OpStep TRUNCATED_ICOSAHEDRON_HK58_CHAMFER63_STEPS[] = {
    {Op::HANKIN, 58.0f * IslamicStarPatterns::D2R}, {Op::CHAMFER, 0.63f}};
/** Authored recipe for truncated_icosahedron_hk58_chamfer63. */
inline constexpr Recipe TRUNCATED_ICOSAHEDRON_HK58_CHAMFER63_RECIPE =
    make_recipe(BaseMesh::TRUNCATED_ICOSAHEDRON,
                TRUNCATED_ICOSAHEDRON_HK58_CHAMFER63_STEPS);

/** Step table for truncated_icosahedron_ambo_relax_truncate33_hk64. */
inline constexpr OpStep
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE33_HK64_STEPS[] = {
        {Op::AMBO},
        {.op = Op::RELAX,
         .bake = &RelaxBakes::truncated_icosahedron_ambo_converged},
        {Op::TRUNCATE, 0.33f},
        {Op::HANKIN, 64.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for truncated_icosahedron_ambo_relax_truncate33_hk64.
 */
inline constexpr Recipe
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE33_HK64_RECIPE =
        make_recipe(BaseMesh::TRUNCATED_ICOSAHEDRON,
                    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE33_HK64_STEPS);

/** Step table for dodecahedron_bevel2_relax_gyro. */
inline constexpr OpStep DODECAHEDRON_BEVEL2_RELAX_GYRO_STEPS[] = {
    {Op::BEVEL, 0.2f},
    {.op = Op::RELAX, .bake = &RelaxBakes::dodecahedron_bevel20_converged},
    {Op::GYRO}};
/** Authored recipe for dodecahedron_bevel2_relax_gyro. */
inline constexpr Recipe DODECAHEDRON_BEVEL2_RELAX_GYRO_RECIPE =
    make_recipe(BaseMesh::DODECAHEDRON, DODECAHEDRON_BEVEL2_RELAX_GYRO_STEPS);

/** Step table for truncated_icosidodecahedron_bevel5_relax_hk77. */
inline constexpr OpStep TRUNCATED_ICOSIDODECAHEDRON_BEVEL5_RELAX_HK77_STEPS[] =
    {{Op::BEVEL, 0.5f},
     {.op = Op::RELAX,
      .bake = &RelaxBakes::truncated_icosidodecahedron_bevel50_relax100},
     {Op::HANKIN, 77.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for truncated_icosidodecahedron_bevel5_relax_hk77.
 */
inline constexpr Recipe TRUNCATED_ICOSIDODECAHEDRON_BEVEL5_RELAX_HK77_RECIPE =
    make_recipe(BaseMesh::TRUNCATED_ICOSIDODECAHEDRON,
                TRUNCATED_ICOSIDODECAHEDRON_BEVEL5_RELAX_HK77_STEPS);

/** Step table for truncated_cube_hk90_meta. */
inline constexpr OpStep TRUNCATED_CUBE_HK90_META_STEPS[] = {
    {Op::HANKIN, 90.0f * IslamicStarPatterns::D2R}, {Op::META}};
/** Authored recipe for truncated_cube_hk90_meta. */
inline constexpr Recipe TRUNCATED_CUBE_HK90_META_RECIPE =
    make_recipe(BaseMesh::TRUNCATED_CUBE, TRUNCATED_CUBE_HK90_META_STEPS);

/** Truncated-octahedron gyro/kis/Hankin step table. */
inline constexpr OpStep TRUNCATED_OCTAHEDRON_GYRO_KIS_HK17_STEPS[] = {
    {Op::GYRO}, {Op::KIS}, {Op::HANKIN, 17.0f * IslamicStarPatterns::D2R}};
/** Authored truncated-octahedron gyro/kis/Hankin recipe outside the registry. */
inline constexpr Recipe TRUNCATED_OCTAHEDRON_GYRO_KIS_HK17_RECIPE = make_recipe(
    BaseMesh::TRUNCATED_OCTAHEDRON, TRUNCATED_OCTAHEDRON_GYRO_KIS_HK17_STEPS);

/** Step table for truncated_icosahedron_ambo_relax_truncate001_hankin59. */
inline constexpr OpStep
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN59_STEPS[] = {
        {Op::AMBO},
        {.op = Op::RELAX,
         .bake = &RelaxBakes::truncated_icosahedron_ambo_converged},
        {Op::TRUNCATE, 0.01f},
        {Op::HANKIN, 59.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for truncated_icosahedron_ambo_relax_truncate001_hankin59.
 */
inline constexpr Recipe
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN59_RECIPE = make_recipe(
        BaseMesh::TRUNCATED_ICOSAHEDRON,
        TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN59_STEPS);

/** Step table for truncated_icosahedron_ambo_relax_truncate001_hankin73. */
inline constexpr OpStep
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN73_STEPS[] = {
        {Op::AMBO},
        {.op = Op::RELAX,
         .bake = &RelaxBakes::truncated_icosahedron_ambo_converged},
        {Op::TRUNCATE, 0.01f},
        {Op::HANKIN, 73.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for truncated_icosahedron_ambo_relax_truncate001_hankin73.
 */
inline constexpr Recipe
    TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN73_RECIPE = make_recipe(
        BaseMesh::TRUNCATED_ICOSAHEDRON,
        TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN73_STEPS);

/** Step table for dodecahedron_hk35_ambo_hk62_ambo_relax_hk42. */
inline constexpr OpStep DODECAHEDRON_HK35_AMBO_HK62_AMBO_RELAX_HK42_STEPS[] = {
    {Op::HANKIN, 35.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::HANKIN, 62.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {.op = Op::RELAX,
     .bake = &RelaxBakes::dodecahedron_hankin_ambo_hankin_ambo_converged},
    {Op::HANKIN, 42.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for dodecahedron_hk35_ambo_hk62_ambo_relax_hk42.
 */
inline constexpr Recipe DODECAHEDRON_HK35_AMBO_HK62_AMBO_RELAX_HK42_RECIPE =
    make_recipe(BaseMesh::DODECAHEDRON,
                DODECAHEDRON_HK35_AMBO_HK62_AMBO_RELAX_HK42_STEPS);

/** Step table for truncated_icosidodecahedron_truncate50d_ambo_dual. */
inline constexpr OpStep
    TRUNCATED_ICOSIDODECAHEDRON_TRUNCATE50D_AMBO_DUAL_STEPS[] = {
        {Op::TRUNCATE, IslamicStarPatterns::TRUNCATE_T_FAR},
        {Op::AMBO},
        {Op::DUAL}};
/**
 * Authored recipe for truncated_icosidodecahedron_truncate50d_ambo_dual.
 */
inline constexpr Recipe
    TRUNCATED_ICOSIDODECAHEDRON_TRUNCATE50D_AMBO_DUAL_RECIPE =
        make_recipe(BaseMesh::TRUNCATED_ICOSIDODECAHEDRON,
                    TRUNCATED_ICOSIDODECAHEDRON_TRUNCATE50D_AMBO_DUAL_STEPS);

/** Step table for truncated_icosahedron_hk54_ambo_hk72. */
inline constexpr OpStep TRUNCATED_ICOSAHEDRON_HK54_AMBO_HK72_STEPS[] = {
    {Op::HANKIN, 54.0f * IslamicStarPatterns::D2R},
    {Op::AMBO},
    {Op::HANKIN, 72.0f * IslamicStarPatterns::D2R}};
/** Authored recipe for truncated_icosahedron_hk54_ambo_hk72. */
inline constexpr Recipe TRUNCATED_ICOSAHEDRON_HK54_AMBO_HK72_RECIPE =
    make_recipe(BaseMesh::TRUNCATED_ICOSAHEDRON,
                TRUNCATED_ICOSAHEDRON_HK54_AMBO_HK72_STEPS);

/** Step table for truncated_icosahedron_truncate50d_ambo_dual. */
inline constexpr OpStep TRUNCATED_ICOSAHEDRON_TRUNCATE50D_AMBO_DUAL_STEPS[] = {
    {Op::TRUNCATE, IslamicStarPatterns::TRUNCATE_T_FAR},
    {Op::AMBO},
    {Op::DUAL}};
/**
 * Authored recipe for truncated_icosahedron_truncate50d_ambo_dual.
 */
inline constexpr Recipe TRUNCATED_ICOSAHEDRON_TRUNCATE50D_AMBO_DUAL_RECIPE =
    make_recipe(BaseMesh::TRUNCATED_ICOSAHEDRON,
                TRUNCATED_ICOSAHEDRON_TRUNCATE50D_AMBO_DUAL_STEPS);

/** Step table for icosahedron_snub_relax_truncate033_hankin62. */
inline constexpr OpStep ICOSAHEDRON_SNUB_RELAX_TRUNCATE033_HANKIN62_STEPS[] = {
    {Op::SNUB, 0.5f, 0.0f},
    {.op = Op::RELAX, .bake = &RelaxBakes::icosahedron_snub_converged},
    {Op::TRUNCATE, 0.33f},
    {Op::HANKIN, 62.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for icosahedron_snub_relax_truncate033_hankin62.
 */
inline constexpr Recipe ICOSAHEDRON_SNUB_RELAX_TRUNCATE033_HANKIN62_RECIPE =
    make_recipe(BaseMesh::ICOSAHEDRON,
                ICOSAHEDRON_SNUB_RELAX_TRUNCATE033_HANKIN62_STEPS);

/** Step table for icosahedron_truncate25_hk60_ambo_relax100_hk60. */
inline constexpr OpStep ICOSAHEDRON_TRUNCATE25_HK60_AMBO_RELAX100_HK60_STEPS[] =
    {{Op::TRUNCATE, 0.25f},
     {Op::HANKIN, 60.0f * IslamicStarPatterns::D2R},
     {Op::AMBO},
     {.op = Op::RELAX,
      .bake = &RelaxBakes::icosahedron_truncate25_hankin60_ambo_relax100},
     {Op::HANKIN, 60.0f * IslamicStarPatterns::D2R}};
/**
 * Authored recipe for icosahedron_truncate25_hk60_ambo_relax100_hk60.
 */
inline constexpr Recipe ICOSAHEDRON_TRUNCATE25_HK60_AMBO_RELAX100_HK60_RECIPE =
    make_recipe(BaseMesh::ICOSAHEDRON,
                ICOSAHEDRON_TRUNCATE25_HK60_AMBO_RELAX100_HK60_STEPS);

/**
 * @brief Which step ops apply_step accepts.
 * @details Composite steps are bevel, gyro, meta, needle and zip; under
 * PRIMITIVE_ONLY they trap.
 */
enum class StepSet : uint8_t { PRIMITIVE_ONLY, ALLOW_COMPOSITE };

/** @brief Requires composite replay permission.
 * @param allow_composite Whether composite steps are permitted. */
HS_HOT_INLINE inline void require_composite(bool allow_composite) {
  HS_CHECK(allow_composite, "apply_step: non-primitive op");
}

/**
 * @brief Applies one step to a builder.
 * @param builder Builder the step runs on.
 * @param step Step to apply.
 * @param steps Which ops are legal.
 */
HS_COLD static void apply_step(SolidBuilder &builder, const OpStep &step,
                               StepSet steps) {
  const bool allow_composite = steps == StepSet::ALLOW_COMPOSITE;
  HS_CHECK(!step.bake || step.op == Op::RELAX,
           "apply_step: only RELAX accepts a bake");
  HS_CHECK(step.twist == 0.0f || step.op == Op::SNUB,
           "apply_step: only SNUB accepts a twist");
  const bool accepts_param = step.op == Op::TRUNCATE || step.op == Op::EXPAND ||
                             step.op == Op::SNUB || step.op == Op::CHAMFER ||
                             step.op == Op::HANKIN || step.op == Op::RELAX ||
                             step.op == Op::BEVEL;
  HS_CHECK(step.param == 0.0f || accepts_param,
           "apply_step: operator takes no parameter");
  HS_CHECK(!step.bake || step.param == 0.0f,
           "apply_step: a baked RELAX step must not specify live iterations");
  switch (step.op) {
  case Op::TRUNCATE:
    HS_CHECK(step.param > 0.0f, "apply_step: TRUNCATE step has no depth");
    builder.truncate(step.param);
    break;
  case Op::EXPAND:
    HS_CHECK(step.param > 0.0f, "apply_step: EXPAND step has no amount");
    builder.expand(step.param);
    break;
  case Op::SNUB:
    HS_CHECK(step.param > 0.0f, "apply_step: SNUB step has no inset");
    builder.snub(step.param, step.twist);
    break;
  case Op::CHAMFER:
    HS_CHECK(step.param > 0.0f, "apply_step: CHAMFER step has no thickness");
    builder.chamfer(step.param);
    break;
  case Op::HANKIN:
    HS_CHECK(step.param > 0.0f, "apply_step: HANKIN step has no contact angle");
    HS_CHECK(step.param <= math::PI_F * 0.5f,
             "apply_step: HANKIN contact angle exceeds pi/2");
    builder.hankin(step.param);
    break;
  case Op::RELAX:
    if (step.bake) {
      builder.relax_baked(*step.bake);
    } else {
      HS_CHECK(step.param >= 1.0f && step.param < 0x1p31f,
               "apply_step: bake-less RELAX step has no valid iteration count");
      builder.relax(static_cast<int>(step.param));
    }
    break;
  case Op::KIS:
    builder.kis();
    break;
  case Op::DUAL:
    builder.dual();
    break;
  case Op::AMBO:
    builder.ambo();
    break;
  case Op::BEVEL:
    require_composite(allow_composite);
    HS_CHECK(step.param > 0.0f, "apply_step: BEVEL step has no depth");
    builder.bevel(step.param);
    break;
  case Op::GYRO:
    require_composite(allow_composite);
    builder.gyro();
    break;
  case Op::META:
    require_composite(allow_composite);
    builder.meta();
    break;
  case Op::NEEDLE:
    require_composite(allow_composite);
    builder.needle();
    break;
  case Op::ZIP:
    require_composite(allow_composite);
    builder.zip();
    break;
  }
}

/**
 * @brief Replays steps from a simple_registry seed.
 * @param seed Index of the base solid.
 * @param steps Steps to apply in order.
 * @param count Number of steps.
 * @param set Whether the steps may use composites.
 * @param a Arena for the result of odd-numbered steps.
 * @param b Arena for the result of even-numbered steps.
 * @return Rebuilt mesh. With no steps, the seed remains in the arena its
 *   generator used. Each step swaps arenas once, including composites.
 */
[[maybe_unused]] HS_COLD static PolyMesh replay_steps(uint8_t seed,
                                                      const OpStep *steps,
                                                      size_t count, StepSet set,
                                                      Arena &a, Arena &b) {
  HS_CHECK(seed < std::size(simple_registry),
           "replay_steps: seed outside simple_registry");
  SolidBuilder builder(simple_registry[seed].generate(a, b), a, b);
  for (size_t i = 0; i < count; ++i)
    apply_step(builder, steps[i], set);
  return builder.build();
}

/** @brief Replays an authored recipe, allowing composite steps.
 * @param recipe Seed and steps to replay.
 * @param a Arena for odd-numbered steps.
 * @param b Arena for even-numbered steps.
 * @return Rebuilt mesh with the arena ownership of replay_steps(). */
[[maybe_unused]] HS_COLD static PolyMesh build_recipe(const Recipe &recipe,
                                                      Arena &a, Arena &b) {
  return replay_steps(recipe.seed, recipe.steps, recipe.count,
                      StepSet::ALLOW_COMPOSITE, a, b);
}

HS_O3_BEGIN

/** @brief Builds the authored chain for one registry recipe.
 * @tparam R Authored recipe to replay.
 * @param a Arena for the result of odd-numbered steps, starting at step 1.
 * @param b Arena for the result of even-numbered steps.
 * @return Rebuilt mesh with the arena ownership of build_recipe(). */
template <const Recipe &R>
HS_FLASH_INLINE inline PolyMesh generate_recipe(Arena &a, Arena &b) {
  return build_recipe(R, a, b);
}

/**
 * @brief Registry of Islamic star-pattern solids.
 */
inline constexpr Entry islamic_registry[] = {
    {"dodecahedron_hk62_ambo_hk62",
     generate_recipe<DODECAHEDRON_HK62_AMBO_HK62_RECIPE>, Category::COMPLEX,
     &DODECAHEDRON_HK62_AMBO_HK62_RECIPE},
    {"truncatedIcosahedron_hk58_chamfer63",
     generate_recipe<TRUNCATED_ICOSAHEDRON_HK58_CHAMFER63_RECIPE>,
     Category::COMPLEX, &TRUNCATED_ICOSAHEDRON_HK58_CHAMFER63_RECIPE},
    {"dodecahedron_ambo_bevel33_relax_hk66",
     generate_recipe<DODECAHEDRON_AMBO_BEVEL33_RELAX_HK66_RECIPE>,
     Category::COMPLEX, &DODECAHEDRON_AMBO_BEVEL33_RELAX_HK66_RECIPE},
    {"truncatedIcosahedron_ambo_relax_truncate33_hk64",
     generate_recipe<TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE33_HK64_RECIPE>,
     Category::COMPLEX,
     &TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE33_HK64_RECIPE},
    {"dodecahedron_bevel2_relax_gyro",
     generate_recipe<DODECAHEDRON_BEVEL2_RELAX_GYRO_RECIPE>, Category::COMPLEX,
     &DODECAHEDRON_BEVEL2_RELAX_GYRO_RECIPE},
    {"truncatedIcosidodecahedron_bevel5_relax_hk77",
     generate_recipe<TRUNCATED_ICOSIDODECAHEDRON_BEVEL5_RELAX_HK77_RECIPE>,
     Category::COMPLEX, &TRUNCATED_ICOSIDODECAHEDRON_BEVEL5_RELAX_HK77_RECIPE},
    {"truncatedCube_hk90_meta",
     generate_recipe<TRUNCATED_CUBE_HK90_META_RECIPE>, Category::COMPLEX,
     &TRUNCATED_CUBE_HK90_META_RECIPE},
    {"truncatedIcosahedron_ambo_relax_truncate001_hankin59",
     generate_recipe<
         TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN59_RECIPE>,
     Category::COMPLEX,
     &TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN59_RECIPE},
    {"truncatedIcosahedron_ambo_relax_truncate001_hankin73",
     generate_recipe<
         TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN73_RECIPE>,
     Category::COMPLEX,
     &TRUNCATED_ICOSAHEDRON_AMBO_RELAX_TRUNCATE001_HANKIN73_RECIPE},
    {"icosahedron_ambo_truncate033_hankin59",
     generate_recipe<ICOSAHEDRON_AMBO_TRUNCATE033_HANKIN59_RECIPE>,
     Category::COMPLEX, &ICOSAHEDRON_AMBO_TRUNCATE033_HANKIN59_RECIPE},
    {"dodecahedron_hk35_ambo_hk62_ambo_relax_hk42",
     generate_recipe<DODECAHEDRON_HK35_AMBO_HK62_AMBO_RELAX_HK42_RECIPE>,
     Category::COMPLEX, &DODECAHEDRON_HK35_AMBO_HK62_AMBO_RELAX_HK42_RECIPE},
    {"octahedron_hk17_ambo_hk73",
     generate_recipe<OCTAHEDRON_HK17_AMBO_HK73_RECIPE>, Category::COMPLEX,
     &OCTAHEDRON_HK17_AMBO_HK73_RECIPE},
    {"icosahedron_kis_gyro", generate_recipe<ICOSAHEDRON_KIS_GYRO_RECIPE>,
     Category::COMPLEX, &ICOSAHEDRON_KIS_GYRO_RECIPE},
    {"truncatedIcosidodecahedron_truncate50d_ambo_dual",
     generate_recipe<TRUNCATED_ICOSIDODECAHEDRON_TRUNCATE50D_AMBO_DUAL_RECIPE>,
     Category::COMPLEX,
     &TRUNCATED_ICOSIDODECAHEDRON_TRUNCATE50D_AMBO_DUAL_RECIPE},
    {"icosidodecahedron_truncate5d_ambo_dual",
     generate_recipe<ICOSIDODECAHEDRON_TRUNCATE5D_AMBO_DUAL_RECIPE>,
     Category::COMPLEX, &ICOSIDODECAHEDRON_TRUNCATE5D_AMBO_DUAL_RECIPE},
    {"snubDodecahedron_truncate5d_ambo_dual",
     generate_recipe<SNUB_DODECAHEDRON_TRUNCATE5D_AMBO_DUAL_RECIPE>,
     Category::COMPLEX, &SNUB_DODECAHEDRON_TRUNCATE5D_AMBO_DUAL_RECIPE},
    {"octahedron_hk34_ambo_hk72",
     generate_recipe<OCTAHEDRON_HK34_AMBO_HK72_RECIPE>, Category::COMPLEX,
     &OCTAHEDRON_HK34_AMBO_HK72_RECIPE},
    {"rhombicuboctahedron_hk63_ambo_hk63",
     generate_recipe<RHOMBICUBOCTAHEDRON_HK63_AMBO_HK63_RECIPE>,
     Category::COMPLEX, &RHOMBICUBOCTAHEDRON_HK63_AMBO_HK63_RECIPE},
    {"truncatedIcosahedron_hk54_ambo_hk72",
     generate_recipe<TRUNCATED_ICOSAHEDRON_HK54_AMBO_HK72_RECIPE>,
     Category::COMPLEX, &TRUNCATED_ICOSAHEDRON_HK54_AMBO_HK72_RECIPE},
    {"dodecahedron_hk54_ambo_hk72",
     generate_recipe<DODECAHEDRON_HK54_AMBO_HK72_RECIPE>, Category::COMPLEX,
     &DODECAHEDRON_HK54_AMBO_HK72_RECIPE},
    {"dodecahedron_hk72_ambo_dual_hk20",
     generate_recipe<DODECAHEDRON_HK72_AMBO_DUAL_HK20_RECIPE>,
     Category::COMPLEX, &DODECAHEDRON_HK72_AMBO_DUAL_HK20_RECIPE},
    {"truncatedIcosahedron_truncate50d_ambo_dual",
     generate_recipe<TRUNCATED_ICOSAHEDRON_TRUNCATE50D_AMBO_DUAL_RECIPE>,
     Category::COMPLEX, &TRUNCATED_ICOSAHEDRON_TRUNCATE50D_AMBO_DUAL_RECIPE},
    {"icosahedron_snub_relax_truncate033_hankin62",
     generate_recipe<ICOSAHEDRON_SNUB_RELAX_TRUNCATE033_HANKIN62_RECIPE>,
     Category::COMPLEX, &ICOSAHEDRON_SNUB_RELAX_TRUNCATE033_HANKIN62_RECIPE},
    {"icosahedron_truncate25_hk60_ambo_relax100_hk60",
     generate_recipe<ICOSAHEDRON_TRUNCATE25_HK60_AMBO_RELAX100_HK60_RECIPE>,
     Category::COMPLEX,
     &ICOSAHEDRON_TRUNCATE25_HK60_AMBO_RELAX100_HK60_RECIPE}};

/** Total number of solids across all three registries. */
inline constexpr int NUM_ENTRIES =
    sizeof(simple_registry) / sizeof(simple_registry[0]) +
    sizeof(catalan_registry) / sizeof(catalan_registry[0]) +
    sizeof(islamic_registry) / sizeof(islamic_registry[0]);

// simple_registry is [Platonic | Archimedean].
/// Platonic entries at the head of simple_registry.
inline constexpr size_t PLATONIC_COUNT = PLATONIC_BASE_MESH_COUNT;
/// Archimedean entries following the Platonic run.
inline constexpr size_t ARCHIMEDEAN_COUNT =
    std::size(simple_registry) - PLATONIC_COUNT;
static_assert(std::string_view(simple_registry[PLATONIC_COUNT - 1].name) ==
                  "icosahedron",
              "PLATONIC_COUNT must end the Platonic run");
static_assert(std::string_view(simple_registry[PLATONIC_COUNT].name) ==
                  "truncatedTetrahedron",
              "PLATONIC_COUNT must start the Archimedean run");

inline constexpr size_t CATALAN_COUNT =
    std::size(catalan_registry); ///< Entries in catalan_registry.
inline constexpr size_t ISLAMIC_COUNT =
    std::size(islamic_registry); ///< Entries in islamic_registry.
// BaseMesh ordinals follow get_entry(): simple_registry, then catalan_registry.
// The enum, labels and registries share Platonic/Catalan slice boundaries.
static_assert(BASE_MESH_COUNT ==
                  PLATONIC_COUNT + ARCHIMEDEAN_COUNT + CATALAN_COUNT,
              "BaseMesh must enumerate simple_registry then catalan_registry");

/**
 * @brief Whether @p label, spaces removed and first letter lowercased, spells
 *        @p name.
 * @param label BaseMesh display label.
 * @param name Registry name.
 * @return True on an exact match.
 */
constexpr bool label_spells_name(const char *label, const char *name) {
  size_t n = 0;
  for (size_t l = 0; label[l] != '\0'; ++l) {
    char c = label[l];
    if (c == ' ')
      continue;
    if (n == 0 && c >= 'A' && c <= 'Z')
      c = static_cast<char>(c - 'A' + 'a');
    if (name[n] != c)
      return false;
    ++n;
  }
  return name[n] == '\0';
}

/**
 * @brief Whether every BASE_MESH_OPTIONS label spells the name of the solid
 *        its ordinal selects.
 * @return True when all labels match.
 */
constexpr bool base_mesh_labels_match_registries() {
  for (size_t i = 0; i < BASE_MESH_COUNT; ++i) {
    const Entry &entry = i < std::size(simple_registry)
                             ? simple_registry[i]
                             : catalan_registry[i - std::size(simple_registry)];
    if (!label_spells_name(BASE_MESH_OPTIONS[i], entry.name))
      return false;
  }
  return true;
}
static_assert(base_mesh_labels_match_registries(),
              "BASE_MESH_OPTIONS must follow simple_registry then "
              "catalan_registry row for row");

namespace Collections {
/**
 * @brief Returns the five Platonic solids.
 * @return Span over the Platonic entries of simple_registry.
 */
inline std::span<const Entry> get_platonic_solids() {
  return std::span<const Entry>(simple_registry, PLATONIC_COUNT);
}
/**
 * @brief Returns the 13 Archimedean solids.
 * @return Span over the Archimedean entries of simple_registry.
 */
inline std::span<const Entry> get_archimedean_solids() {
  return std::span<const Entry>(simple_registry + PLATONIC_COUNT,
                                ARCHIMEDEAN_COUNT);
}
/**
 * @brief Returns all simple (Platonic and Archimedean) solids.
 * @return Span over the entire simple_registry.
 */
inline std::span<const Entry> get_simple_solids() {
  return std::span<const Entry>(simple_registry);
}
/**
 * @brief Returns all Catalan solids.
 * @return Span over the entire catalan_registry.
 */
inline std::span<const Entry> get_catalan_solids() {
  return std::span<const Entry>(catalan_registry);
}
/**
 * @brief Returns all Islamic star-pattern solids.
 * @return Span over the entire islamic_registry.
 */
inline std::span<const Entry> get_islamic_solids() {
  return std::span<const Entry>(islamic_registry);
}
} // namespace Collections

/**
 * @brief The three solid registries in flat global-index order.
 * @return Spans over the simple, then Catalan, then Islamic registries.
 */
inline constexpr std::array<std::span<const Entry>, 3> all_registries() {
  return {std::span<const Entry>(simple_registry),
          std::span<const Entry>(catalan_registry),
          std::span<const Entry>(islamic_registry)};
}

/**
 * @brief Tests whether every registered recipe's seed indexes simple_registry.
 * @return True when no entry carries an out-of-range Recipe::seed.
 */
inline constexpr bool all_recipe_seeds_in_range() {
  for (std::span<const Entry> reg : all_registries())
    for (const Entry &entry : reg)
      if (entry.recipe && entry.recipe->seed >= std::size(simple_registry))
        return false;
  return true;
}
static_assert(all_recipe_seeds_in_range(),
              "Recipe::seed must index simple_registry");

/**
 * @brief Tests whether every entry's Category matches the registry it sits in.
 * @return True when islamic_registry is uniformly COMPLEX and the other two are
 * uniformly SIMPLE.
 */
inline constexpr bool all_categories_match_registry() {
  for (const Entry &entry : simple_registry)
    if (entry.category != Category::SIMPLE)
      return false;
  for (const Entry &entry : catalan_registry)
    if (entry.category != Category::SIMPLE)
      return false;
  for (const Entry &entry : islamic_registry)
    if (entry.category != Category::COMPLEX)
      return false;
  return true;
}
static_assert(all_categories_match_registry(),
              "Category must be COMPLEX on islamic_registry and SIMPLE "
              "everywhere else");

/**
 * @brief Tests whether every Islamic star-pattern entry carries an authored Recipe.
 * @return True when no islamic_registry entry has a null recipe.
 */
inline constexpr bool all_islamic_entries_have_recipes() {
  for (const Entry &entry : islamic_registry)
    if (!entry.recipe)
      return false;
  return true;
}
static_assert(all_islamic_entries_have_recipes(),
              "every islamic_registry entry needs its authored Recipe; the "
              "lowering and morph-feasibility sweeps skip recipe-less entries");

/**
 * @brief Finds a registry entry by name across all registries.
 * @param name Candidate solid name.
 * @return Pointer to the matching entry, or nullptr when no name matches.
 */
inline const Entry *find_entry(std::string_view name) {
  for (std::span<const Entry> reg : all_registries())
    for (const Entry &entry : reg)
      if (name == entry.name)
        return &entry;
  return nullptr;
}

/**
 * @brief Looks up a registry entry by global index across all three registries.
 * @param index Zero-based index in [0, NUM_ENTRIES); traps if out of range.
 * @return Reference to the entry at that index.
 */
inline const Entry &get_entry(size_t index) {
  HS_CHECK(index < static_cast<size_t>(NUM_ENTRIES),
           "Solids::get_entry: index out of range");

  for (std::span<const Entry> reg : all_registries()) {
    if (index < reg.size())
      return reg[index];
    index -= reg.size();
  }
  __builtin_unreachable();
}

/**
 * @brief Builds a named solid and copies the result into the geometry arena.
 * @param geom Long-lived arena that backs the returned mesh.
 * @param a Arena for the result of odd-numbered steps, starting at step 1.
 * @param b Arena for the result of even-numbered steps.
 * @param name Registry name of the solid to build; traps if unknown.
 * @return The finalized solid mesh owned by geom.
 */
[[maybe_unused]] HS_FLASH_INLINE inline PolyMesh
get_by_name(Arena &geom, Arena &a, Arena &b, std::string_view name) {
  const Entry *entry = find_entry(name);
  HS_CHECK(entry, "Solids::get_by_name: unknown solid name");
  return finalize_solid(entry->generate(a, b), geom);
}

/**
 * @brief Builds a registry solid's unit vertex directions plus per-vertex
 *        orientation quaternions and nearest-neighbour gaps.
 * @param scratch Arena for the result of odd-numbered steps, starting at step 1.
 * @param temp Arena for the result of even-numbered steps.
 * @param entry Resolved registry entry for the solid.
 * @param max_points Capacity of the output arrays; traps if exceeded.
 * @param points Out: vertex directions projected onto the unit sphere.
 * @param quats Out: per-vertex Y-axis-to-direction rotations.
 * @param nn_angle Out: per-vertex nearest-neighbour angle (radians), for
 *        sizing per-vertex geometry to its local gap.
 * @return The vertex count written.
 */
[[maybe_unused]] HS_FLASH_MEMBER inline int
build_vertex_directions(Arena &scratch, Arena &temp, const Entry &entry,
                        int max_points, math::Vector *points,
                        math::Quaternion *quats, float *nn_angle) {
  PolyMesh mesh = entry.generate(scratch, temp);
  int count = static_cast<int>(mesh.vertices.size());
  HS_CHECK(count <= max_points,
           "build_vertex_directions: vertex count exceeds capacity");
  for (int i = 0; i < count; ++i) {
    points[i] = mesh.vertices[i].normalized();
    quats[i] = math::make_rotation(math::Y_AXIS, points[i]);
  }
  for (int i = 0; i < count; ++i) {
    float max_dot = -1.0f;
    for (int j = 0; j < count; ++j)
      if (j != i)
        max_dot = std::max(max_dot, math::dot(points[i], points[j]));
    nn_angle[i] = acosf(hs::clamp(max_dot, -1.0f, 1.0f));
  }
  return count;
}

HS_O3_END

} // namespace Solids
