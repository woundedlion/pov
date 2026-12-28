/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file base_mesh.h
 * @brief Base mesh identities, geometry ceilings, and authoring labels.
 */
#include <cstddef>
#include <cstdint>
#include <iterator>

namespace Solids {

/** @brief Platonic, Archimedean, and Catalan base meshes. */
#define HS_BASE_MESH_LIST(X)                                                   \
  X(TETRAHEDRON, "Tetrahedron")                                                \
  X(CUBE, "Cube")                                                              \
  X(OCTAHEDRON, "Octahedron")                                                  \
  X(DODECAHEDRON, "Dodecahedron")                                              \
  X(ICOSAHEDRON, "Icosahedron")                                                \
  X(TRUNCATED_TETRAHEDRON, "Truncated Tetrahedron")                            \
  X(CUBOCTAHEDRON, "Cuboctahedron")                                            \
  X(TRUNCATED_CUBE, "Truncated Cube")                                          \
  X(TRUNCATED_OCTAHEDRON, "Truncated Octahedron")                              \
  X(RHOMBICUBOCTAHEDRON, "Rhombicuboctahedron")                                \
  X(TRUNCATED_CUBOCTAHEDRON, "Truncated Cuboctahedron")                        \
  X(SNUB_CUBE, "Snub Cube")                                                    \
  X(ICOSIDODECAHEDRON, "Icosidodecahedron")                                    \
  X(TRUNCATED_DODECAHEDRON, "Truncated Dodecahedron")                          \
  X(TRUNCATED_ICOSAHEDRON, "Truncated Icosahedron")                            \
  X(RHOMBICOSIDODECAHEDRON, "Rhombicosidodecahedron")                          \
  X(TRUNCATED_ICOSIDODECAHEDRON, "Truncated Icosidodecahedron")                \
  X(SNUB_DODECAHEDRON, "Snub Dodecahedron")                                    \
  X(TRIAKIS_TETRAHEDRON, "Triakis Tetrahedron")                                \
  X(RHOMBIC_DODECAHEDRON, "Rhombic Dodecahedron")                              \
  X(TRIAKIS_OCTAHEDRON, "Triakis Octahedron")                                  \
  X(TETRAKIS_HEXAHEDRON, "Tetrakis Hexahedron")                                \
  X(DELTOIDAL_ICOSITETRAHEDRON, "Deltoidal Icositetrahedron")                  \
  X(DISDYAKIS_DODECAHEDRON, "Disdyakis Dodecahedron")                          \
  X(PENTAGONAL_ICOSITETRAHEDRON, "Pentagonal Icositetrahedron")                \
  X(RHOMBIC_TRIACONTAHEDRON, "Rhombic Triacontahedron")                        \
  X(TRIAKIS_ICOSAHEDRON, "Triakis Icosahedron")                                \
  X(PENTAKIS_DODECAHEDRON, "Pentakis Dodecahedron")                            \
  X(DELTOIDAL_HEXECONTAHEDRON, "Deltoidal Hexecontahedron")                    \
  X(DISDYAKIS_TRIACONTAHEDRON, "Disdyakis Triacontahedron")                    \
  X(PENTAGONAL_HEXECONTAHEDRON, "Pentagonal Hexecontahedron")

/** @brief Base mesh identity; ordinals follow HS_BASE_MESH_LIST order. */
enum class BaseMesh : uint8_t {
/// X-macro row as a BaseMesh enumerator.
#define HS_BASE_MESH_ENUM(name, label) name,
  HS_BASE_MESH_LIST(HS_BASE_MESH_ENUM)
#undef HS_BASE_MESH_ENUM
};

/// Number of BaseMesh enumerators.
inline constexpr size_t BASE_MESH_COUNT =
    static_cast<size_t>(BaseMesh::PENTAGONAL_HEXECONTAHEDRON) + 1;
/// Platonic solids lead BaseMesh, through ICOSAHEDRON.
inline constexpr size_t PLATONIC_BASE_MESH_COUNT = 5;

/** @name Base mesh bounds for arena storage
 * Largest counts over the BaseMesh solids.
 * @{ */
/** @brief Vertex count ceiling. */
inline constexpr size_t MAX_SOLID_VERTICES = 120;
/** @brief Flat face-index slots; each undirected edge is walked twice. */
inline constexpr size_t MAX_SOLID_FACE_SLOTS = 360;
/** @brief Face count ceiling. */
inline constexpr size_t MAX_SOLID_FACES = 120;
/** @brief Unique edges implied by MAX_SOLID_FACE_SLOTS. */
inline constexpr size_t MAX_SOLID_EDGES = MAX_SOLID_FACE_SLOTS / 2;
/** @} */

/// Display labels, indexed by BaseMesh ordinal.
inline constexpr const char *BASE_MESH_OPTIONS[] = {
#define HS_BASE_MESH_LABEL(name, label) label,
    HS_BASE_MESH_LIST(HS_BASE_MESH_LABEL)
#undef HS_BASE_MESH_LABEL
};

/**
 * @brief Whether a catalog id is a mesh's display label in lowercase, with
 *        hyphens for spaces.
 * @param id Catalog id.
 * @param mesh Base mesh the id names.
 * @return True on an exact match.
 */
consteval bool id_matches_label(const char *id, BaseMesh mesh) {
  for (const char *label = BASE_MESH_OPTIONS[static_cast<size_t>(mesh)]; *label;
       ++label) {
    char c = *label;
    if (c >= 'A' && c <= 'Z')
      c = static_cast<char>(c - 'A' + 'a');
    if (*id++ != (c == ' ' ? '-' : c))
      return false;
  }
  return *id == '\0';
}

/// C++ spellings (`BaseMesh::NAME`), indexed by BaseMesh ordinal.
inline constexpr const char *BASE_MESH_EXPORT_OPTIONS[] = {
#define HS_BASE_MESH_EXPORT(name, label) "BaseMesh::" #name,
    HS_BASE_MESH_LIST(HS_BASE_MESH_EXPORT)
#undef HS_BASE_MESH_EXPORT
};
#undef HS_BASE_MESH_LIST

static_assert(BASE_MESH_COUNT == std::size(BASE_MESH_OPTIONS));
static_assert(BASE_MESH_COUNT == std::size(BASE_MESH_EXPORT_OPTIONS));
static_assert(PLATONIC_BASE_MESH_COUNT ==
              static_cast<size_t>(BaseMesh::ICOSAHEDRON) + 1);

} // namespace Solids
