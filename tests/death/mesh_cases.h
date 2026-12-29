/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for mesh topology and operator guards. */

#include "tests/death/context.h"

namespace hs_test::death_tests {

/**
 * @brief Builds a PolyMesh from an explicit face-count and flat index list.
 * @param mesh Mesh to populate.
 * @param arena Arena backing the mesh arrays.
 * @param num_verts Vertex count; positions are zero-initialized.
 * @param counts Per-face side counts.
 * @param num_faces Number of entries in @p counts.
 * @param indices Flat per-face vertex index list.
 * @param num_indices Number of entries in @p indices.
 */
inline void build_polymesh(PolyMesh &mesh, Arena &arena, size_t num_verts,
                           const uint8_t *counts, size_t num_faces,
                           const uint16_t *indices, size_t num_indices) {
  mesh.vertices.bind(arena, num_verts);
  for (size_t i = 0; i < num_verts; ++i)
    mesh.vertices.push_back(math::Vector{});
  mesh.face_counts.bind(arena, num_faces);
  for (size_t i = 0; i < num_faces; ++i)
    mesh.face_counts.push_back(opaque(counts[i]));
  mesh.faces.bind(arena, num_indices);
  for (size_t i = 0; i < num_indices; ++i)
    mesh.faces.push_back(opaque(indices[i]));
}

/**
 * @brief Borrows opaque side counts, faces and offsets into a fresh MeshState.
 * @param counts Per-face side counts.
 * @param index_count Length of the flat face list; entry i holds index i.
 * @param offsets Per-face offsets; empty borrows no offsets span.
 * @param topology_key Key borrowed with the topology span.
 * @param topology Per-face topology classes; empty borrows no topology span.
 */
inline void death_set_borrowed(std::initializer_list<uint8_t> counts,
                               uint16_t index_count,
                               std::initializer_list<uint16_t> offsets,
                               uint32_t topology_key = 0,
                               std::initializer_list<uint16_t> topology = {}) {
  static uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  ArenaVector<uint8_t> count_list(arena, counts.size());
  for (uint8_t count : counts)
    count_list.push_back(opaque(count));
  ArenaVector<uint16_t> faces(arena, index_count);
  for (uint16_t i = 0; i < index_count; ++i)
    faces.push_back(opaque(i));
  ArenaVector<uint16_t> offset_list;
  ArenaSpan<uint16_t> offset_span;
  if (offsets.size() > 0) {
    offset_list.bind(arena, offsets.size());
    for (uint16_t offset : offsets)
      offset_list.push_back(opaque(offset));
    offset_span = ArenaSpan<uint16_t>(offset_list);
  }
  ArenaVector<uint16_t> topology_list;
  ArenaSpan<uint16_t> topology_span;
  if (topology.size() > 0) {
    topology_list.bind(arena, topology.size());
    for (uint16_t cls : topology)
      topology_list.push_back(opaque(cls));
    topology_span = ArenaSpan<uint16_t>(topology_list);
  }
  MeshState m;
  m.set_borrowed(ArenaSpan<uint8_t>(count_list), ArenaSpan<uint16_t>(faces),
                 offset_span, topology_span, opaque(topology_key));
  (void)m.num_faces();
}

/** @brief Vertex-bit payload words a tetrahedron bake needs (3 per vertex). */
inline constexpr size_t TETRAHEDRON_BAKE_WORDS = 3 * 4;

/**
 * @brief Builds a tetrahedron plus a relax bake that matches it exactly.
 * @param mesh Mesh to populate.
 * @param arena Arena backing the mesh arrays.
 * @param bits Payload storage, TETRAHEDRON_BAKE_WORDS words, filled with the
 *        mesh's own vertex bits; must outlive the relax_baked() call.
 * @return Bake relax_baked() accepts until the caller perturbs one field.
 * @details The source mesh's own vertices make both source and payload hashes
 *          match.
 */
inline MeshOps::RelaxBake
build_matching_relax_bake(PolyMesh &mesh, Arena &arena, uint32_t *bits) {
  build_solid<Solids::Tetrahedron>(mesh, arena);
  uint32_t output_hash = MeshOps::FNV1A_BASIS;
  for (size_t i = 0; i < mesh.vertices.size(); ++i) {
    const math::Vector &v = mesh.vertices[i];
    bits[3 * i] = std::bit_cast<uint32_t>(v.x);
    bits[3 * i + 1] = std::bit_cast<uint32_t>(v.y);
    bits[3 * i + 2] = std::bit_cast<uint32_t>(v.z);
    for (size_t k = 0; k < 3; ++k)
      output_hash = MeshOps::fnv1a_step(output_hash, bits[3 * i + k]);
  }
  MeshOps::RelaxBake bake{};
  bake.name = "death_tetrahedron";
  bake.vertex_bits = bits;
  bake.vertex_count = static_cast<uint16_t>(mesh.vertices.size());
  bake.face_count = static_cast<uint16_t>(mesh.get_face_counts_size());
  bake.index_count = static_cast<uint16_t>(mesh.get_faces_size());
  bake.iterations = 0;
  bake.source_hash = MeshOps::relax_source_hash(mesh);
  bake.topology_hash = MeshOps::relax_topology_hash(mesh);
  bake.output_hash = output_hash;
  return bake;
}

/** @brief Death case: a face loop exceeding its side limit must trap. */
inline void case_mesh_face_loop_side_limit() {
  static uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  const uint8_t COUNTS[] = {3};
  const uint16_t INDICES[] = {0, 1, 2};
  PolyMesh mesh;
  build_polymesh(mesh, arena, 3, COUNTS, 1, INDICES, 3);
  HalfEdgeMesh half_edges(arena, mesh);
  MeshOps::face_loop(half_edges, half_edges.faces[0].half_edge, opaque(2),
                     [](uint16_t) {});
}

/**
 * @brief Death case: CompiledHankin::clone rejects a self-aliased destination.
 * @details clone() resets dst before copying, so a self-clone empties
 *          the source and yields an empty pattern.
 */
inline void case_hankin_clone_aliases_dst() {
  static uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  CompiledHankin compiled;
  CompiledHankin::clone(compiled, compiled, arena);
}

/** @brief Death case: CompiledHankin::clone rejects a borrow-mode source. */
inline void case_hankin_clone_borrowed_source() {
  static uint8_t geom_buf[16384];
  static uint8_t scratch_buf[16384];
  Arena geom(geom_buf, sizeof(geom_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));
  PolyMesh cube;
  build_solid<Solids::Cube>(cube, geom);
  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, geom, scratch,
                          MeshOps::BaseVertices::BORROW);
  death_admitted();
  CompiledHankin copy;
  CompiledHankin::clone(compiled, copy, geom);
}

/** @brief Death case: MeshOps::transform rejects a borrowed source. */
inline void case_mesh_transform_borrowed_source() {
  static uint8_t buf[16384];
  static uint8_t scratch_buf[16384];
  Arena arena(buf, sizeof(buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));
  PolyMesh cube;
  build_solid<Solids::Cube>(cube, arena);
  MeshState owned, borrowed, again;
  MeshOps::compile(cube, owned, arena, scratch);
  MeshOps::transform(owned, borrowed, arena);
  death_admitted();
  MeshOps::transform(borrowed, again, arena);
}

/** @brief Death case: borrowed face counts must span the face list. */
inline void case_mesh_state_set_borrowed_counts_short_span() {
  death_set_borrowed({3}, 4, {});
}

/** @brief Death case: borrowed topology needs one class per face. */
inline void case_mesh_state_set_borrowed_topology_size_mismatch() {
  death_set_borrowed({3}, 3, {}, 0, {1, 2});
}

/**
 * @brief Death case: a face-offsets span with the wrong length must trap.
 * @details The accessors index offsets by face, so an offsets array that is
 *          not one entry per face would read past its end.
 */
inline void case_mesh_state_set_borrowed_offsets_count_mismatch() {
  death_set_borrowed({3}, 3, {0, 3}); // 2 offsets for 1 face
}

/**
 * @brief Death case: face offsets that do not span the flat faces list must
 *        trap.
 * @details The last offset plus that face's count must
 *          reach the end of the flat list, or a walk of the final face reads
 *          short of the data the view claims to cover.
 */
inline void case_mesh_state_set_borrowed_offsets_short_span() {
  death_set_borrowed({3}, 4, {0}); // 0 + 3 != 4
}

/**
 * @brief Death case: an empty topology span carrying a non-zero key must trap.
 * @details The key names the connectivity a topology was classified for.
 */
inline void case_mesh_state_set_borrowed_keyed_empty_topology() {
  death_set_borrowed({3}, 3, {}, 0x1234u);
}

/**
 * @brief Death case: face offsets that are not the counts' prefix sum must trap.
 * @details A nonzero leading offset shifts the first face into the next
 *          face's indices even when the total count matches the span.
 */
inline void case_mesh_state_set_borrowed_offsets_not_prefix_sum() {
  death_set_borrowed({3, 3}, 6, {1, 3}); // prefix sum starts at 0
}

/**
 * @brief Builds half-edges for a mesh whose connectivity must be rejected.
 * @param num_verts Vertex count.
 * @param counts Side count of each face.
 * @param num_faces Number of entries in @p counts.
 * @param indices Flat vertex index list.
 * @param num_indices Number of entries in @p indices.
 */
inline void half_edge_rejects(size_t num_verts, const uint8_t *counts,
                              size_t num_faces, const uint16_t *indices,
                              size_t num_indices) {
  static uint8_t buf[2048];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh;
  build_polymesh(mesh, arena, num_verts, counts, num_faces, indices,
                 num_indices);
  HalfEdgeMesh half_edges(arena, mesh);
  (void)half_edges.faces.size();
}

/**
 * @brief Death case: a zero-side face must trap while building half-edges.
 * @details A zero-count face emits no half-edges yet still claims a face slot.
 */
inline void case_half_edge_zero_side_face() {
  constexpr uint8_t COUNTS[] = {0, 3};
  constexpr uint16_t INDICES[] = {0, 1, 2};
  half_edge_rejects(3, COUNTS, 2, INDICES, 3);
}

/**
 * @brief Death case: >2 half-edges on one undirected edge must trap.
 * @details Three faces share edge (0,1), so the pairing
 *          pass sees a run of three where a 2-manifold allows at most two.
 */
inline void case_half_edge_non_manifold_edge() {
  constexpr uint8_t COUNTS[] = {3, 3, 3};
  constexpr uint16_t INDICES[] = {0, 1, 2, 0, 1, 3, 0, 1, 4};
  half_edge_rejects(5, COUNTS, 3, INDICES, 9);
}

/**
 * @brief Death case: two faces wound the same way around a shared edge must
 *        trap.
 * @details Both triangles traverse edge (0,1) in the
 *          same direction, so the undirected pairing key matches.
 */
inline void case_half_edge_inconsistent_winding() {
  constexpr uint8_t COUNTS[] = {3, 3};
  constexpr uint16_t INDICES[] = {0, 1, 2, 0, 1, 3};
  half_edge_rejects(4, COUNTS, 2, INDICES, 6);
}

/**
 * @brief Death case: a face side count past uint8_t must trap.
 * @details Traps instead of wrapping the uint8_t face_counts entry.
 */
inline void case_mesh_narrow_face_count() {
  uint8_t c = MeshOps::narrow_face_count(opaque(UINT8_MAX + 1));
  (void)c;
}

/** @brief Death case: an open mesh must trap the closed-manifold requirement. */
inline void case_mesh_require_closed_manifold() {
  static uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  const uint8_t COUNTS[] = {3};
  const uint16_t INDICES[] = {0, 1, 2};
  PolyMesh mesh;
  build_polymesh(mesh, arena, 3, COUNTS, 1, INDICES, 3);
  HalfEdgeMesh half_edges(arena, mesh);
  // unpaired
  MeshOps::require_closed_manifold(half_edges, arena, "death");
}

/**
 * @brief Death case: a bowtie vertex must trap the closed-manifold requirement.
 * @details Two tetrahedra joined at vertex 0 are closed
 *          and edge-manifold, so only the fan pass catches them.
 */
inline void case_mesh_require_vertex_manifold() {
  static uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  const uint8_t COUNTS[] = {3, 3, 3, 3, 3, 3, 3, 3};
  const uint16_t INDICES[] = {0, 1, 2, 0, 2, 3, 0, 3, 1, 1, 3, 2,
                              0, 4, 5, 0, 5, 6, 0, 6, 4, 4, 6, 5};
  PolyMesh mesh;
  build_polymesh(mesh, arena, 7, COUNTS, 8, INDICES, 24);
  HalfEdgeMesh half_edges(arena, mesh);
  // split fan at vertex 0
  MeshOps::require_closed_manifold(half_edges, arena, "death");
}

/**
 * @brief Death case: a half-edge mesh whose faces have different side counts
 *        must trap even when the census matches.
 * @details The reuse overloads walk face loops from the
 *          half-edge mesh while sizing and indexing from the source mesh, so a
 *          {3,4} pairing against a {4,3} source shares (V,F,I) yet emits every
 *          face from the wrong span.
 */
inline void case_mesh_require_matching_face_sides() {
  static uint8_t buf[2048];
  Arena arena(buf, sizeof(buf));
  const uint8_t HE_COUNTS[] = {3, 4};
  const uint8_t MESH_COUNTS[] = {4, 3};
  const uint16_t INDICES[] = {0, 1, 2, 3, 4, 5, 6};
  PolyMesh he_source;
  build_polymesh(he_source, arena, 7, HE_COUNTS, 2, INDICES, 7);
  HalfEdgeMesh half_edges(arena, he_source);
  PolyMesh mesh;
  build_polymesh(mesh, arena, 7, MESH_COUNTS, 2, INDICES, 7);
  // face 1 starts at 3 in he_source, 4 in mesh
  MeshOps::require_matching_half_edges(half_edges, mesh, "death");
}

/**
 * @brief Death case: side counts that outrun the flat index list must trap.
 */
inline void case_mesh_require_matching_half_edge_census() {
  static uint8_t buf[2048];
  Arena arena(buf, sizeof(buf));
  const uint8_t HE_COUNTS[] = {3, 3};
  const uint8_t MESH_COUNTS[] = {3, 4};
  const uint16_t INDICES[] = {0, 1, 2, 3, 4, 5};
  PolyMesh he_source;
  build_polymesh(he_source, arena, 7, HE_COUNTS, 2, INDICES, 6);
  HalfEdgeMesh half_edges(arena, he_source);
  PolyMesh mesh;
  // counts sum to 7 over a 6-entry index list
  build_polymesh(mesh, arena, 7, MESH_COUNTS, 2, INDICES, 6);
  MeshOps::require_matching_half_edges(half_edges, mesh, "death");
}

/**
 * @brief Death case: loops naming a different mesh's faces must trap.
 * @details Census, side counts and vertex range all
 *          match between two meshes over the same vertex set, so only the loop
 *          head vertices distinguish a connectivity built from the wrong mesh.
 */
inline void case_mesh_require_matching_half_edge_loops() {
  static uint8_t buf[2048];
  Arena arena(buf, sizeof(buf));
  const uint8_t COUNTS[] = {3, 3};
  const uint16_t HE_INDICES[] = {0, 1, 2, 3, 4, 5};
  const uint16_t MESH_INDICES[] = {0, 2, 1, 3, 4, 5};
  PolyMesh he_source;
  build_polymesh(he_source, arena, 6, COUNTS, 2, HE_INDICES, 6);
  HalfEdgeMesh half_edges(arena, he_source);
  PolyMesh mesh;
  // face 0 winds 0,2,1 in mesh and 0,1,2 in he_source
  build_polymesh(mesh, arena, 6, COUNTS, 2, MESH_INDICES, 6);
  MeshOps::require_matching_half_edges(half_edges, mesh, "death");
}

/** @brief Death case: reconcile endpoints with different sizes must trap. */
inline void case_reconcile_vertices_size_mismatch() {
  static uint8_t identity_buf[64];
  static uint8_t target_buf[64];
  static uint8_t scratch_buf[64];
  Arena identity_arena(identity_buf, sizeof(identity_buf));
  Arena target(target_buf, sizeof(target_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));
  PolyMesh identity;
  identity.vertices.bind(identity_arena, 1);
  identity.vertices.push_back(math::Vector{});
  PolyMesh authored;
  PolyMesh out;
  MeshOps::reconcile_vertices(identity, authored, out, target, scratch);
}

/** @brief Reconciles two vertex sets with independent storage.
 * @param source Identity vertices.
 * @param destination Authored vertices. */
inline void reconcile_points(std::initializer_list<math::Vector> source,
                             std::initializer_list<math::Vector> destination) {
  uint8_t identity_buf[128], authored_buf[128], target_buf[128],
      scratch_buf[128];
  Arena identity_arena(identity_buf, sizeof(identity_buf));
  Arena authored_arena(authored_buf, sizeof(authored_buf));
  Arena target(target_buf, sizeof(target_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));
  PolyMesh identity, authored, out;
  identity.vertices.bind(identity_arena, source.size());
  identity.vertices.append_bulk(source.begin(), source.size());
  authored.vertices.bind(authored_arena, destination.size());
  authored.vertices.append_bulk(destination.begin(), destination.size());
  MeshOps::reconcile_vertices(identity, authored, out, target, scratch);
}

/** @brief Equal z coordinates cannot certify a distant vertex. */
inline void case_reconcile_vertices_unmatched() {
  reconcile_points({math::X_AXIS}, {math::Y_AXIS});
}

/** @brief Two identity vertices cannot share an authored match. */
inline void case_reconcile_vertices_not_bijective() {
  reconcile_points({math::Z_AXIS, math::Z_AXIS}, {math::Z_AXIS, math::Y_AXIS});
}

/** @brief Rejects output aliasing a reconciliation input. */
inline void case_reconcile_vertices_aliased_output() {
  static uint8_t target_bytes[128], scratch_bytes[128];
  Arena target(target_bytes, sizeof(target_bytes));
  Arena scratch(scratch_bytes, sizeof(scratch_bytes));
  PolyMesh identity, authored;
  MeshOps::reconcile_vertices(identity, authored, identity, target, scratch);
}

/** @brief Death case: reconciling a vertex-less endpoint pair must trap. */
inline void case_reconcile_vertices_empty() {
  static uint8_t target_buf[64];
  static uint8_t scratch_buf[64];
  Arena target(target_buf, sizeof(target_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));
  PolyMesh identity;
  PolyMesh authored;
  PolyMesh out;
  MeshOps::reconcile_vertices(identity, authored, out, target, scratch);
}

/** @brief Death case: narrowing an index past the int16 topology range must trap. */
inline void case_mesh_narrow_index() {
  size_t over = static_cast<size_t>(INT16_MAX) + 1;
  uint16_t i = MeshOps::narrow_index(opaque(over)); // > INT16_MAX
  (void)i;
}

/** @brief Medial rejects aliased target and scratch arenas. */
inline void case_medial_aliased_arenas() {
  static uint8_t buf[64];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh, out;
  ArenaVector<math::Vector> positions;
  MeshOps::medial(mesh, out, positions, arena, arena);
}

/** @brief Death case: medial rejects an input used as both outputs. */
inline void case_medial_aliases_input() {
  static uint8_t target_buf[64];
  static uint8_t temp_buf[64];
  Arena target(target_buf, sizeof(target_buf));
  Arena temp(temp_buf, sizeof(temp_buf));
  PolyMesh mesh;
  MeshOps::medial(mesh, mesh, mesh.vertices, target, temp);
}

/**
 * @brief Applies an operator to an empty mesh with one shared arena.
 * @tparam Op Mesh operator type.
 * @param op Callable taking the mesh and the arena to pass as target and temp.
 */
template <typename Op> inline void aliased_arenas_reject(Op op) {
  static uint8_t buf[64];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh;
  op(mesh, arena);
}

/** @brief Hankin rejects one arena passed as both target and temp. */
inline void case_hankin_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::hankin(mesh, arena, arena, opaque(0.4f));
  });
}

/** @brief `needle` rejects one arena passed as both target and temp. */
inline void case_needle_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::needle(mesh, arena, arena);
  });
}

/** @brief Death case: zip rejects one arena passed as both target and temp. */
inline void case_zip_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::zip(mesh, arena, arena);
  });
}

/** @brief Death case: gyro rejects one arena passed as both target and temp. */
inline void case_gyro_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::gyro(mesh, arena, arena);
  });
}

/** @brief Death case: bevel rejects one arena passed as both target and temp. */
inline void case_bevel_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::bevel(mesh, arena, arena);
  });
}

/** @brief Death case: ambo rejects one arena passed as both target and temp. */
inline void case_ambo_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::ambo(mesh, arena, arena);
  });
}

/** @brief Death case: truncate rejects one arena passed as both target and temp. */
inline void case_truncate_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::truncate(mesh, arena, arena);
  });
}

/** @brief Death case: expand rejects one arena passed as both target and temp. */
inline void case_expand_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::expand(mesh, arena, arena);
  });
}

/** @brief Death case: chamfer rejects one arena passed as both target and temp. */
inline void case_chamfer_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::chamfer(mesh, arena, arena);
  });
}

/** @brief Death case: snub rejects one arena passed as both target and temp. */
inline void case_snub_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::snub(mesh, arena, arena);
  });
}

/** @brief Death case: meta rejects one arena passed as both target and temp. */
inline void case_meta_aliased_arenas() {
  aliased_arenas_reject([](const PolyMesh &mesh, Arena &arena) {
    MeshOps::meta(mesh, arena, arena);
  });
}

/**
 * @brief Death case: MeshOps::compile rejects one arena passed as both the
 *        geometry arena and the scratch arena.
 */
inline void case_mesh_compile_aliased_arenas() {
  static uint8_t buf[64];
  Arena arena(buf, sizeof(buf));
  PolyMesh src;
  MeshState dst;
  MeshOps::compile(src, dst, arena, arena);
}

/** @brief Death case: MeshOps::clone rejects a self-aliased destination. */
inline void case_mesh_ops_clone_aliases_dst() {
  static uint8_t buf[64];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh;
  MeshOps::clone(mesh, mesh, arena);
}

/** @brief Death case: MeshState::clone rejects a self-aliased destination. */
inline void case_mesh_state_clone_aliases_dst() {
  static uint8_t buf[64];
  Arena arena(buf, sizeof(buf));
  MeshState mesh;
  MeshState::clone(mesh, mesh, arena);
}

/**
 * @brief Death case: MeshOps::transform rejects a self-aliased destination.
 * @details Binding the output vertices empties the source vertex array
 *          before the copy, leaving faces with no vertices.
 */
inline void case_mesh_transform_aliases_source() {
  static uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  MeshState mesh;
  MeshOps::transform(mesh, mesh, arena);
}

/**
 * @brief Source, target and temp arenas with a source mesh for a Conway case.
 * @tparam SOURCE Source arena capacity in bytes.
 * @tparam TARGET Target arena capacity in bytes.
 * @tparam TEMP Temp arena capacity in bytes.
 */
template <size_t SOURCE = 4096, size_t TARGET = 4096, size_t TEMP = 4096>
struct ConwayArenas {
  uint8_t source_buf[SOURCE];                   ///< Source storage.
  uint8_t target_buf[TARGET];                   ///< Target storage.
  uint8_t temp_buf[TEMP];                       ///< Temp storage.
  Arena source{source_buf, sizeof(source_buf)}; ///< Source mesh arena.
  Arena target{target_buf, sizeof(target_buf)}; ///< Output arena.
  Arena temp{temp_buf, sizeof(temp_buf)};       ///< Operator scratch.
  PolyMesh mesh;                                ///< Operator input.
};

/** @brief Death case: chamfer rejects the face-collapse endpoint. */
inline void case_chamfer_collapsed_endpoint() {
  static ConwayArenas<> a;
  build_solid<Solids::Tetrahedron>(a.mesh, a.source);
  MeshOps::chamfer(a.mesh, a.target, a.temp, opaque(1.0f));
}

/** @brief Death case: snub rejects the face-collapse endpoint. */
inline void case_snub_collapsed_endpoint() {
  static ConwayArenas<> a;
  build_solid<Solids::Tetrahedron>(a.mesh, a.source);
  MeshOps::snub(a.mesh, a.target, a.temp, opaque(1.0f));
}

/** @brief Death case: expand rejects the face-collapse endpoint. */
inline void case_expand_collapsed_endpoint() {
  static ConwayArenas<> a;
  build_solid<Solids::Tetrahedron>(a.mesh, a.source);
  MeshOps::expand(a.mesh, a.target, a.temp, opaque(1.0f));
}

/** @brief Death case: truncate rejects a depth past one. */
inline void case_truncate_depth_over_one() {
  static ConwayArenas<> a;
  build_solid<Solids::Tetrahedron>(a.mesh, a.source);
  MeshOps::truncate(a.mesh, a.target, a.temp, opaque(1.5f));
}

/** @brief Death case: a Conway morph operator rejects an empty mesh. */
inline void case_conway_empty_mesh() {
  static uint8_t target_buf[64];
  static uint8_t temp_buf[64];
  Arena target(target_buf, sizeof(target_buf));
  Arena temp(temp_buf, sizeof(temp_buf));
  PolyMesh mesh;
  MeshOps::truncate(mesh, target, temp, opaque(0.25f));
}

/** @brief Death case: a Conway morph operator rejects an open one-face mesh. */
inline void case_conway_degenerate_mesh() {
  static ConwayArenas<1024> a;
  const uint8_t COUNTS[] = {3};
  const uint16_t INDICES[] = {0, 1, 2};
  build_polymesh(a.mesh, a.source, 3, COUNTS, 1, INDICES, 3);
  MeshOps::truncate(a.mesh, a.target, a.temp, opaque(0.25f));
}

/** @brief Death case: only the target arena is small enough to exhaust. */
inline void case_conway_target_exhausted() {
  static ConwayArenas<65536, 16, 65536> a;
  build_solid<Solids::Tetrahedron>(a.mesh, a.source);
  MeshOps::truncate(a.mesh, a.target, a.temp, opaque(0.25f));
}

/** @brief Perturbs a matching mesh and bake before guarded replay.
 * @tparam Perturb Callable editing the bake or mesh.
 * @param perturb Invalidating edit. */
template <typename Perturb> void relax_baked_rejects(Perturb perturb) {
  static uint8_t source_buf[4096];
  static uint8_t target_buf[4096];
  Arena source(source_buf, sizeof(source_buf));
  Arena target(target_buf, sizeof(target_buf));
  uint32_t bits[TETRAHEDRON_BAKE_WORDS];
  PolyMesh mesh;
  MeshOps::RelaxBake bake = build_matching_relax_bake(mesh, source, bits);
  perturb(bake, mesh);
  (void)MeshOps::relax_baked(mesh, target, bake);
}

/** @brief A nonfinite corner cannot enter the angle sort alongside finite corners. */
inline void case_mesh_nonfinite_corner() {
  static uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh;
  constexpr uint8_t COUNTS[] = {3, 3};
  constexpr uint16_t FACES[] = {0, 1, 2, 3, 4, 5};
  build_polymesh(mesh, arena, 6, COUNTS, 2, FACES, 6);
  const float M = opaque(std::numeric_limits<float>::max());
  mesh.vertices[0] = math::Vector(M, 0, 0);
  mesh.vertices[1] = math::Vector(-M, 0, 0);
  mesh.vertices[2] = math::Vector(-M, 1, 0);
  mesh.vertices[4] = math::Vector(2, 0, 0);
  mesh.vertices[5] = math::Vector(0, 1, 0);
  MeshOps::classify_faces_by_topology(mesh, arena, arena, arena);
}

/** @brief Topology classification rejects an out-of-range face index. */
inline void case_classify_face_index_out_of_range() {
  static uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh;
  constexpr uint8_t COUNTS[] = {3};
  constexpr uint16_t FACES[] = {0, 1, 3};
  build_polymesh(mesh, arena, 3, COUNTS, 1, FACES, 3);
  MeshOps::classify_faces_by_topology(mesh, arena, arena, arena);
}

/** @brief Topology classification rejects a NaN vertex. */
inline void case_mesh_nan_vertex() {
  static uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh;
  constexpr uint8_t COUNTS[] = {3};
  constexpr uint16_t FACES[] = {0, 1, 2};
  build_polymesh(mesh, arena, 3, COUNTS, 1, FACES, 3);
  mesh.vertices[0].x = opaque(std::numeric_limits<float>::quiet_NaN());
  mesh.vertices[1] = math::Vector(1, 0, 0);
  mesh.vertices[2] = math::Vector(0, 1, 0);
  MeshOps::classify_faces_by_topology(mesh, arena, arena, arena);
}

/**
 * @brief Death case: relax_baked rejects a bake whose vertex count differs from
 *        the source mesh.
 */
inline void case_relax_baked_dimension_mismatch() {
  relax_baked_rejects([](MeshOps::RelaxBake &bake, PolyMesh &) {
    bake.vertex_count = opaque<uint16_t>(bake.vertex_count + 1);
  });
}

/**
 * @brief Death case: relax_baked rejects a bake whose topology hash differs.
 * @details Dimensions alone do not pin connectivity.
 */
inline void case_relax_baked_topology_mismatch() {
  relax_baked_rejects([](MeshOps::RelaxBake &bake, PolyMesh &) {
    bake.topology_hash = opaque(bake.topology_hash ^ 1u);
  });
}

/**
 * @brief Death case: relax_baked rejects a bake from different source vertices.
 * @details Topology and dimensions do not identify parameterized operators whose
 *          connectivity is invariant across parameter values.
 */
inline void case_relax_baked_source_mismatch() {
  relax_baked_rejects([](MeshOps::RelaxBake &, PolyMesh &mesh) {
    mesh.vertices[0].x += opaque(4.0f / MeshOps::RELAX_SOURCE_SCALE);
  });
}

/** @brief A source outside the signed identity grid fails before conversion. */
inline void case_relax_baked_source_overflow() {
  relax_baked_rejects([](MeshOps::RelaxBake &, PolyMesh &mesh) {
    mesh.vertices[0].x = opaque(0x1p21f);
  });
}

/**
 * @brief Death case: relax_baked rejects a payload whose re-hash differs from
 *        the bake's output hash.
 * @details Covers the baked vertex words themselves.
 */
inline void case_relax_baked_output_hash_mismatch() {
  relax_baked_rejects([](MeshOps::RelaxBake &bake, PolyMesh &) {
    bake.output_hash = opaque(bake.output_hash ^ 1u);
  });
}

/** @brief Flat face indices for mismatched side counts. */
inline constexpr uint16_t MISMATCH_INDICES[] = {0, 1, 2, 3};

/**
 * @brief Death case: HalfEdgeMesh rejects counts shorter than its flat index
 * list.
 */
inline void case_half_edge_face_counts_short() {
  constexpr uint8_t COUNTS[] = {3};
  half_edge_rejects(4, COUNTS, 1, MISMATCH_INDICES, opaque<size_t>(4));
}

/**
 * @brief Death case: HalfEdgeMesh rejects counts longer than its flat index
 * list.
 */
inline void case_half_edge_face_counts_long() {
  constexpr uint8_t COUNTS[] = {4};
  half_edge_rejects(4, COUNTS, 1, MISMATCH_INDICES, opaque<size_t>(3));
}

/** @brief Death case: HalfEdgeMesh rejects a face index past the vertices. */
inline void case_half_edge_face_index_out_of_range() {
  constexpr uint8_t COUNTS[] = {3};
  constexpr uint16_t INDICES[] = {0, 1, 3};
  half_edge_rejects(3, COUNTS, 1, INDICES, 3);
}

/**
 * @brief Compiles a one-face mesh whose connectivity must be rejected.
 * @param num_verts Vertex count.
 * @param count Side count of the face.
 * @param indices Flat vertex index list.
 * @param num_indices Number of entries in @p indices.
 */
inline void compile_rejects(size_t num_verts, uint8_t count,
                            const uint16_t *indices, size_t num_indices) {
  static uint8_t src_buf[1024];
  static uint8_t dst_buf[1024];
  static uint8_t scratch_buf[1024];
  Arena src_arena(src_buf, sizeof(src_buf));
  Arena dst_arena(dst_buf, sizeof(dst_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));
  PolyMesh mesh;
  MeshState compiled;
  build_polymesh(mesh, src_arena, num_verts, &count, 1, indices, num_indices);
  MeshOps::compile(mesh, compiled, dst_arena, scratch);
}

/** @brief Death case: MeshOps::compile rejects a face index past the vertices. */
inline void case_mesh_compile_face_index_out_of_range() {
  constexpr uint16_t INDICES[] = {0, 1, 3};
  compile_rejects(3, 3, INDICES, 3);
}

/**
 * @brief Death case: MeshOps::compile rejects counts shorter than its index
 * list.
 */
inline void case_mesh_compile_face_counts_short() {
  compile_rejects(4, 3, MISMATCH_INDICES, opaque<size_t>(4));
}

/**
 * @brief Death case: MeshOps::compile rejects counts longer than its index
 * list.
 */
inline void case_mesh_compile_face_counts_long() {
  compile_rejects(4, 4, MISMATCH_INDICES, opaque<size_t>(3));
}

/** @brief Builds triangles spanning more than 16 bits of flat indices.
 * @param mesh Receives the triangles.
 * @param src_arena Owns the mesh storage. */
inline void build_oversized_face_span(PolyMesh &mesh, Arena &src_arena) {
  // The last triangle starts at 65535 and ends at 65538.
  constexpr size_t FACES = 21846;
  mesh.vertices.bind(src_arena, 3);
  for (int i = 0; i < 3; ++i)
    mesh.vertices.push_back(math::Vector{});
  mesh.face_counts.bind(src_arena, FACES);
  mesh.faces.bind(src_arena, FACES * 3);
  for (size_t f = 0; f < FACES; ++f) {
    mesh.face_counts.push_back(opaque<uint8_t>(3));
    for (uint16_t k = 0; k < 3; ++k)
      mesh.faces.push_back(opaque(k));
  }
}

/** @brief Topology classification rejects more than 65535 flat indices. */
inline void case_classify_face_span_over_16bit() {
  static uint8_t buf[256 * 1024];
  Arena arena(buf, sizeof(buf));
  PolyMesh mesh;
  build_oversized_face_span(mesh, arena);
  MeshOps::classify_faces_by_topology(mesh, arena, arena, arena);
}

/**
 * @brief Death case: MeshOps::compile rejects a face whose span ends past the
 *        16-bit index range even though its start offset still fits.
 */
inline void case_mesh_compile_face_span_over_16bit() {
  static uint8_t src_buf[256 * 1024];
  static uint8_t dst_buf[256 * 1024];
  static uint8_t scratch_buf[1024];
  Arena src_arena(src_buf, sizeof(src_buf));
  Arena dst_arena(dst_buf, sizeof(dst_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));

  PolyMesh mesh;
  build_oversized_face_span(mesh, src_arena);
  MeshState compiled;
  MeshOps::compile(mesh, compiled, dst_arena, scratch);
}

/**
 * @brief Death case: update_hankin rejects a retained topology that no
 *        classification of this pattern's output ever produced.
 * @details The topology array survives an angle re-solve, so a mesh pointed at
 *          a new pattern would carry stale class ids.
 */
inline void case_update_hankin_stale_topology() {
  static uint8_t geom_buf[64 * 1024];
  static uint8_t scratch_buf[64 * 1024];
  Arena geom(geom_buf, sizeof(geom_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, geom);
  CompiledHankin compiled;
  MeshOps::compile_hankin(cube, compiled, geom, scratch);

  MeshState mesh;
  mesh.topology.bind(geom, compiled.face_counts.size());
  for (size_t i = 0; i < compiled.face_counts.size(); ++i)
    mesh.topology.push_back(opaque<uint16_t>(0));
  MeshOps::update_hankin(compiled, mesh, geom, opaque(0.0f));
  (void)mesh.num_faces();
}

/** @brief Tests Hankin patterns with equal counts and different connectivity.
 * @param borrowed Whether the destination borrows the cube topology. */
inline void update_hankin_cross_pattern(bool borrowed) {
  static uint8_t geom_buf[192 * 1024];
  static uint8_t scratch_buf[128 * 1024];
  Arena geom(geom_buf, sizeof(geom_buf));
  Arena scratch(scratch_buf, sizeof(scratch_buf));

  PolyMesh cube;
  build_solid<Solids::Cube>(cube, geom);
  CompiledHankin cube_pattern;
  MeshOps::compile_hankin(cube, cube_pattern, geom, scratch);

  MeshState source;
  MeshOps::update_hankin(cube_pattern, source, geom, opaque(0.0f));
  MeshOps::classify_faces_by_topology(source, scratch, scratch, geom);

  MeshState view;
  if (borrowed)
    view.set_borrowed(ArenaSpan<uint8_t>(source.face_counts),
                      ArenaSpan<uint16_t>(source.faces),
                      ArenaSpan<uint16_t>(source.face_offsets),
                      ArenaSpan<uint16_t>(source.topology),
                      source.topology_key);
  MeshState &mesh = borrowed ? view : source;

  PolyMesh octa;
  build_solid<Solids::Octahedron>(octa, geom);
  CompiledHankin octa_pattern;
  MeshOps::compile_hankin(octa, octa_pattern, geom, scratch);
  MeshOps::update_hankin(octa_pattern, mesh, geom, opaque(0.0f));
  (void)mesh.num_faces();
}

/** @brief An owned topology must match the compiled pattern. */
inline void case_update_hankin_dual_seed_topology() {
  update_hankin_cross_pattern(false);
}

/** @brief A borrowed topology must match the compiled pattern. */
inline void case_update_hankin_borrowed_stale_topology() {
  update_hankin_cross_pattern(true);
}

/**
 * @brief Death case: update_hankin rejects a non-finite contact angle.
 */
inline void case_update_hankin_nonfinite_angle() {
  static uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  CompiledHankin compiled;
  MeshState mesh;
  MeshOps::update_hankin(compiled, mesh, arena,
                         opaque(std::numeric_limits<float>::quiet_NaN()));
}

/** @brief Solving Hankin vertices requires compiled corner data. */
inline void case_solve_hankin_missing_corners() {
  static uint8_t buf[1024];
  Arena arena(buf, sizeof(buf));
  ArenaVector<math::Vector> vertices;
  MeshOps::solve_hankin_vertices(CompiledHankin{}, vertices, arena,
                                 opaque(0.0f));
}

/** @brief Reconciliation cannot retain output in its scratch arena. */
inline void case_reconcile_aliased_arenas() {
  static uint8_t storage[64];
  Arena arena(storage, sizeof(storage));
  PolyMesh identity, authored, out;
  MeshOps::reconcile_vertices(identity, authored, out, arena, arena);
}

} // namespace hs_test::death_tests
