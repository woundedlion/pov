/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file HankinSolids.h
 * @brief Hankin interlace patterns over Platonic and Archimedean solids.
 */

#include "core/math/scalar_kernels.h"
#include "core/platform/effect_identity.h"
#include "core/animation/orientation.h"
#include "core/engine/engine.h"
#include "core/render/scan/mesh_motion.h"

namespace hs_test {
namespace conway_soak_tests {
struct HankinWalkProbe;
} // namespace conway_soak_tests
namespace effects_tests {
struct HankinSolidsWhiteBox;
} // namespace effects_tests
} // namespace hs_test

namespace HankinSolidsDetail {
/** @brief Strap alpha and rim blend weights during shape transitions. */
struct ShapeWeights {
  float strap_open = 1.0f;     ///< Opening strap alpha and rim blend.
  float strap_close = 1.0f;    ///< Closing strap rim blend.
  float strap_terminal = 1.0f; ///< Terminal strap alpha.
  float star_close = 1.0f;     ///< Midpoint star rim blend.
};

/** @brief A hankin-cycle frame's colour handoffs at both frame endpoints. */
struct FrameHandoff {
  ShapeWeights current;              ///< Shape weights at this draw.
  ShapeWeights previous;             ///< Shape weights a frame ago.
  float strap_blend = 1.0f;          ///< Strap crossfade weight at this draw.
  float previous_strap_blend = 1.0f; ///< Strap crossfade weight a frame ago.
  bool moves = false; ///< Whether the two endpoints draw different frames.
};
} // namespace HankinSolidsDetail

/**
 * @brief Renders Hankin interlace patterns over Platonic/Archimedean solids.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @details Sweeps every solid once in registry order, morphing along deterministic
 * shortest Conway edge-graph paths between sweeps.
 * Faces are colored by topology class.
 */
template <int W, int H> class HankinSolids : public Effect {
public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::HankinSolids::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /** Frames in one interlace-angle sweep. */
  static constexpr int HANKIN_SWEEP_FRAMES = 80;
  /** Frames between successive starts of the tetrahedron sweep. */
  static constexpr int FULL_CYCLE_FRAMES = []() constexpr {
    using namespace ConwayGraph;
    int frames = NUM_NODES * (HANKIN_SWEEP_FRAMES + 1);
    for (int from = 0; from < NUM_NODES; ++from) {
      const int dest = (from + 1) % NUM_NODES;
      for (int node = from; node != dest;) {
        const int edge = next_edge_toward(node, dest, 0);
        frames += SWEEP_FRAMES + (EDGES[edge].settle ? SETTLE_FRAMES : 0);
        node = edge_other_end(edge, node);
      }
    }
    return frames;
  }();
  /** @brief Frames in one cycle: every leg of the tetrahedron sweep.
   * @return FULL_CYCLE_FRAMES. */
  static consteval size_t cycle_frames() {
    return static_cast<size_t>(FULL_CYCLE_FRAMES);
  }

  /**
   * @brief Constructs the effect with a W x H canvas and empty filter pipeline.
   */
  HS_FLASH_MEMBER HankinSolids()
      : Effect(W, H, pipeline_config<decltype(filters)>({.strobe = true})),
        filters() {}

  /** Render-path peak over the show: the column basis, the transformed mesh,
   * the scan's face scratch, column projections and row pads and, on morph
   * frames, the swept mesh, its previous vertices and compile output. */
  static constexpr size_t SCRATCH_A_BYTES = 26 * 1024;
  /** Largest of the generation intermediates, the morph-cycle Persist set, and
   * a morph frame's blended palette LUTs. */
  static constexpr size_t SCRATCH_B_BYTES = 32 * 1024;
  /** Persistent partition this split leaves on the device. */
  static constexpr size_t DEVICE_PERSISTENT_BYTES =
      ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.device_persistent();
  static_assert(SCRATCH_A_BYTES + SCRATCH_B_BYTES < DEVICE_GLOBAL_ARENA_SIZE,
                "HankinSolids scratch split leaves no device persistent arena");

  /**
   * @brief Sizes arenas, registers params, seeds the graph walk, and starts
   * the interlace sweep/morph cycle.
   */
  HS_FLASH_MEMBER void init() override {
    ArenaSplit{SCRATCH_A_BYTES, SCRATCH_B_BYTES}.configure();
    register_described_params<&HankinSolids::parameter_fields>(params);

    timeline.add(0, Animation::RandomWalk<W>(
                        orientation, math::Y_AXIS, noise,
                        Animation::RandomWalk<W>::Options::Languid()));

    palette_bank.bake_all(persistent_arena);

    // Every family seed derives from this registry tetrahedron, so a reverse
    // bridge regenerates it frame-exactly.
    hs::generate(persistent_arena, [&](Arena &target, Arena &a, Arena &b) {
      seed_base =
          Solids::finalize_solid(Solids::Platonic::tetrahedron(a, b), target);
    });
    node = ConwayGraph::TETRAHEDRON;
    hs::log("Loading shape: '%s'", Solids::simple_registry[node].name);
    seed_identity = ConwayGraph::TETRAHEDRON;
    dest = node;

    MeshPaletteBank::shuffle_indices(palette_idx);
    hs::generate(persistent_arena, [&](Arena &target, Arena &a, Arena &) {
      compiled_hankin = CompiledHankin();
      MeshOps::compile_hankin(seed_base, compiled_hankin, target, a);
      hankin_mesh.clear();
      MeshOps::update_hankin(compiled_hankin, hankin_mesh, target,
                             params.hankin_angle);
      record_node_faces(seed_base);
    });
    classify_mesh_topology(hankin_mesh);
    land_palettes();
    // First cycle has no predecessor to crossfade from.
    strap_from = palette_idx;

    start_hankin_cycle();
  }

  /**
   * @brief Advances the timeline by one frame and renders into the canvas.
   */
  void draw_frame() override {
    Canvas canvas(*this);
    {
      HS_PROFILE(hk_timeline_step);
      timeline.step(canvas);
    }
  }

  /** @brief Tracks manual changes to the paused interlace sweep. */
  void parameter_written() override {
    if (anims_paused && params.hankin_angle != sweep_angle)
      manual_angle = true;
  }

private:
  friend struct ::hs_test::conway_soak_tests::HankinWalkProbe;
  friend struct ::hs_test::effects_tests::HankinSolidsWhiteBox;

  static constexpr int NUM_PALETTES = MeshPaletteBank::N;
  /** Largest node base-mesh face count (snub_dodecahedron, F = 92). */
  static constexpr size_t MAX_NODE_FACES = 92;
  /** Largest hankin mesh face count (star faces plus the rosette/strap faces
   * born inside them). */
  static constexpr size_t MAX_HANKIN_FACES = 256;
  /** Frames over which the terminal rosette sliver fades out. */
  static constexpr int STRAP_TERMINAL_FRAMES = 3;
  /** Frames shaping a face into or out of its neighbor at strap birth/close
   * and the midpoint star collapse. */
  static constexpr int SHAPE_FRAMES = 6;
  /** star_rim_palette sentinel: no rosette resolved for this star face yet. */
  static constexpr uint8_t NO_RIM = 0xFF;
  /** Strap-crossfade window: frames of the hankin sweep over which a reborn
   * strap slot glides from its previous color to the fresh target. */
  static constexpr int STRAP_BLEND_FRAMES = 20;

  MeshPaletteBank palette_bank;

  /** @brief Records node palettes and resolves host and star-rim palettes. */
  HS_FLASH_MEMBER void land_palettes() {
    record_node_palettes();
    resolve_host_faces();
  }

  /**
   * @brief Records node and rim palettes and arms the new cycle's strap crossfade.
   * @param prev_idx Slot -> palette assignment the previous cycle displayed.
   * @param prev_used Slots the previous cycle put on screen at all.
   */
  HS_FLASH_MEMBER void
  land_palettes(const std::array<int, NUM_PALETTES> &prev_idx,
                const bool (&prev_used)[NUM_PALETTES]) {
    land_palettes();
    prepare_strap_crossfade(prev_idx, prev_used);
  }

  /**
   * @brief Classifies mesh faces into topology groups.
   * @param mesh Mesh whose faces are classified; the result is stored in
   * persistent_arena.
   */
  HS_FLASH_MEMBER void classify_mesh_topology(MeshState &mesh) {
    MeshOps::classify_faces_by_topology(mesh, scratch_arena_a, scratch_arena_b,
                                        persistent_arena);
  }

  /**
   * @brief Records the node base mesh's face count and unit centroids for the
   * next leg's palette handoff.
   * @param base The arrived node's base mesh, in emission order.
   */
  HS_FLASH_MEMBER void record_node_faces(const PolyMesh &base) {
    node_faces = base.face_counts.size();
    HS_CHECK(node_faces <= MAX_NODE_FACES,
             "HankinSolids: node base mesh exceeds the face-handoff capacity");
    MeshOps::face_centroids_into(base, node_face_centroid);
  }

  /**
   * @brief Records the displayed palette of every node base face (via the
   * hankin star-face identity mapping) for the next leg's handoff.
   */
  HS_FLASH_MEMBER void record_node_palettes() {
    HS_CHECK(node_faces <= hankin_mesh.topology.size(),
             "HankinSolids: node face count exceeds the hankin "
             "classification");
    MeshPaletteBank::assign_by_class(hankin_mesh.topology.data(), node_faces,
                                     palette_idx, node_face_palette);
  }

  /** @brief Clamped cubic ramp over a frame span.
   * @param frames Elapsed frames.
   * @param span Frames until the ramp reaches one.
   * @return Ramp weight in [0, 1]. */
  static HS_HOT_INLINE float ramp_weight(float frames, int span) {
    if (frames <= 0)
      return 0.0f;
    if (frames >= span)
      return 1.0f;
    return math::cubic_kernel(static_cast<float>(frames) /
                              static_cast<float>(span));
  }

  /** @brief Strap-crossfade weight.
   * @param cycle_frame Frames since the opening bookend.
   * @return Clamped blend weight. */
  static float strap_blend_weight(int cycle_frame) {
    return ramp_weight(cycle_frame, STRAP_BLEND_FRAMES);
  }

  /** @brief Collapse-shaping weight.
   * @param frames_away Frames from the collapse.
   * @return Clamped shape weight. */
  static float shape_weight(float frames_away) {
    return ramp_weight(frames_away, SHAPE_FRAMES);
  }

  using ShapeWeights = HankinSolidsDetail::ShapeWeights;
  using FrameHandoff = HankinSolidsDetail::FrameHandoff;

  HS_FLASH_MEMBER static ShapeWeights shape_weights(float cycle_frame) {
    const float to_close = HANKIN_SWEEP_FRAMES - cycle_frame;
    const float from_mid = cycle_frame - HANKIN_SWEEP_FRAMES / 2;
    return {shape_weight(cycle_frame), shape_weight(to_close),
            hs::clamp(static_cast<float>(to_close) / STRAP_TERMINAL_FRAMES,
                      0.0f, 1.0f),
            shape_weight(from_mid < 0 ? -from_mid : from_mid)};
  }

  /**
   * @brief Colour handoff weights of a hankin-cycle draw at both endpoints.
   * @param cycle_frame Cycle frame drawn now.
   * @param previous_frame Cycle frame drawn a frame ago; equal to
   * @p cycle_frame when the draw has no previous endpoint.
   * @return Shape and strap crossfade weights at both endpoints.
   */
  HS_FLASH_MEMBER static FrameHandoff frame_handoff(int cycle_frame,
                                                    int previous_frame) {
    return {shape_weights(cycle_frame), shape_weights(previous_frame),
            strap_blend_weight(cycle_frame), strap_blend_weight(previous_frame),
            cycle_frame != previous_frame};
  }

  static ShapeWeights manual_shape_weights(float angle) {
    const float unit_angle = hs::clamp(angle / (math::PI_F * 0.5f), 0.0f, 1.0f);
    const float frame =
        (HANKIN_SWEEP_FRAMES / math::PI_F) * asinf(sqrtf(unit_angle));
    return shape_weights(frame);
  }

  /**
   * @brief Records a hankin-cycle draw.
   * @param cycle_frame Cycle frame drawn now.
   * @return The cycle frame the cycle drew last, or @p cycle_frame for the
   * cycle's first draw and with temporal sampling off.
   */
  HS_FLASH_MEMBER int record_cycle_draw(int cycle_frame) {
    const int previous = drawn_cycle.start(cycle_frame);
    drawn_cycle.capture(cycle_frame);
    return previous;
  }

  static auto sweep_wave() {
    return math::sin_wave(0.0f, math::PI_F / 2.0f, 1.0f, 0.0f);
  }

  /**
   * @brief Resolves the per-slot palette LUTs one hankin-cycle frame shades
   * with, split by face role.
   * @param cycle_frame Sprite draws since the cycle's opening bookend.
   * @param column_blend Per-column shading reads the blend endpoints directly.
   * @param blended Per-slot storage for this frame's blend results.
   * @param star_by_slot Receives the star-face LUT per class slot: always the
   * assignment's bank entry, bitwise.
   * @param strap_by_slot Receives the strap-face LUT per class slot: armed
   * slots run a (from, to) pre-blend over the opening window; unarmed slots,
   * and every slot past the window, alias the star entry. Per-column endpoint
   * shading also aliases the star entry.
   * @param scratch Arena receiving mid-blend LUT bakes (frame lifetime).
   */
  void resolve_hankin_slot_luts(
      int cycle_frame, bool column_blend, BakedPalette (&blended)[NUM_PALETTES],
      const BakedPalette *(&star_by_slot)[NUM_PALETTES],
      const BakedPalette *(&strap_by_slot)[NUM_PALETTES], Arena &scratch) {
    const float w = strap_blend_weight(cycle_frame);
    const bool blending = !column_blend && w < 1.0f;
    for (int s = 0; s < NUM_PALETTES; ++s) {
      star_by_slot[s] = &palette_bank.bank.entries[palette_idx[s]].view();
      if (blending && (strap_blend_mask & (1u << s))) {
        blended[s] = bake_palette_blend(
            scratch, palette_bank.bank.entries[strap_from[s]],
            palette_bank.bank.entries[palette_idx[s]], w);
        strap_by_slot[s] = &blended[s];
      } else {
        strap_by_slot[s] = star_by_slot[s];
      }
    }
  }

  /**
   * @brief Arms the opening-window strap crossfade for the new hankin cycle.
   * @param prev_idx Slot -> palette assignment the previous cycle displayed.
   * @param prev_used Slots the previous cycle put on screen at all.
   * @details A strap-bearing slot opens at its previous cycle's displayed
   * color, or with no on-screen predecessor at the host palette of its first
   * emitted strap face, and glides to its fresh target. A slot whose opening
   * color already equals its target does not arm.
   */
  HS_FLASH_MEMBER void
  prepare_strap_crossfade(const std::array<int, NUM_PALETTES> &prev_idx,
                          const bool (&prev_used)[NUM_PALETTES]) {
    strap_blend_mask = 0;
    for (int s = 0; s < NUM_PALETTES; ++s)
      strap_from[s] = palette_idx[s];
    // A slot whose first face opens on its target arms nothing and must not
    // fall through to a later face's host.
    bool slot_seen[NUM_PALETTES] = {};
    // host_face_palette is filled only over the compiled face range.
    const size_t faces = compiled_hankin.face_counts.size();
    for (size_t f = node_faces; f < faces; ++f) {
      const int slot = MeshPaletteBank::slot_of(hankin_mesh.topology[f]);
      if (slot_seen[slot])
        continue;
      slot_seen[slot] = true;
      const int from = prev_used[slot] ? prev_idx[slot] : host_face_palette[f];
      if (from != palette_idx[slot]) {
        strap_from[slot] = from;
        strap_blend_mask |= static_cast<uint8_t>(1u << slot);
      }
    }
  }

  /**
   * @brief Builds the clean node mesh at one end of an edge from the held
   * seed — the registry chain, decomposed.
   * @param e Edge whose endpoint mesh is built.
   * @param to_end True for the t_to end, false for the t_from end.
   * @param seed_base Held seed mesh.
   * @param a Output arena for even pipeline stages.
   * @param b Scratch arena for odd pipeline stages.
   * @return The endpoint mesh: the leg seed at t = 0, the ambo crossover at
   * t = 0.5, the relaxed canonical form at a settled end, and ambo(seed) at
   * the jitterbug bridge's octahedron end.
   */
  static HS_FLASH_MEMBER PolyMesh node_mesh_at(const PolyMesh &seed_base,
                                               const ConwayGraph::EdgeSpec &e,
                                               bool to_end, Arena &a,
                                               Arena &b) {
    float t = to_end ? e.t_to : e.t_from;
    PolyMesh seed;
    MeshOps::clone(seed_base, seed, a);
    Solids::SolidBuilder builder(std::move(seed), a, b);
    if (!ConwayGraph::is_platonic(e.seed_solid))
      builder.ambo();
    if (ConwayGraph::is_jitterbug_edge(e) && to_end) {
      // snub(tetra, 0.5, -pi/3) is the octahedron with 12 pairwise-coincident
      // vertices; ambo(tetra) is the same octahedron with clean topology.
      builder.ambo();
    } else if (t > 0.0f) {
      switch (e.op) {
      case ConwayGraph::MorphOp::TRUNCATE:
        builder.truncate(t);
        break;
      case ConwayGraph::MorphOp::EXPAND:
        builder.expand(t);
        break;
      case ConwayGraph::MorphOp::SNUB:
        builder.snub(t, to_end ? e.twist_to : e.twist_from);
        break;
      case ConwayGraph::MorphOp::CHAMFER:
        builder.chamfer(t);
        break;
      }
      if (e.settle && to_end)
        builder.relax(ConwayGraph::SETTLE_RELAX_ITERATIONS);
    }
    return builder.build();
  }

  /**
   * @brief Camera-rotates and scans one mesh, each column seeing the camera
   * at its sweep time and, while the mesh's vertices move, the vertices at
   * their capture times.
   * @tparam ScanFn Callable (const MeshState &) scanning the rotated mesh.
   * @param canvas Target canvas to draw into.
   * @param mesh Source mesh in model space at the current endpoint.
   * @param path The mesh's model-space vertex path over the frame.
   * @param state_moves Whether the scan's per-column shading state moves.
   * @param scan Scans the rotated mesh into the canvas.
   */
  template <typename ScanFn>
  HS_FLASH_MEMBER void scan_path(Canvas &canvas, const MeshState &mesh,
                                 const Scan::ModelPath &path, bool state_moves,
                                 ScanFn &&scan) {
    const Scan::NoRipples ripples;
    const size_t count = mesh.vertices.size();
    const float bound = Scan::motion_bound(path, count, ripples);
    const bool active = Scan::mesh_motion_active<W>(bound);
    ScratchScope scratch_a_guard(scratch_arena_a);
    ScratchScope scratch_b_guard(scratch_arena_b);
    const Scan::ColumnBasis column_basis = Scan::prepare_column_basis<W, H>(
        scratch_arena_a, orientation, state_moves || active);
    Scan::ColumnBasisScope column_scope(canvas, column_basis);
    MeshState &rotated_mesh = *scratch_arena_a.make<MeshState>();
    const Scan::EndpointCamera camera = path.leg
                                            ? Scan::EndpointCamera(orientation)
                                            : Scan::EndpointCamera::none();
    Scan::ModelPath placed = path;
    Scan::MotionPlan plan;
    {
      HS_PROFILE(hk_mesh_transform);
      const OrientTransformer turn(orientation);
      MeshOps::transform(mesh, rotated_mesh, scratch_arena_a, turn);
      // A lerped path turns to camera space once instead of per capture.
      if (active && !path.leg && path.previous) {
        math::Vector *current = scratch_arena_b.allocate_n<math::Vector>(count);
        math::Vector *previous =
            scratch_arena_b.allocate_n<math::Vector>(count);
        for (size_t i = 0; i < count; ++i) {
          current[i] = rotated_mesh.vertices[i];
          previous[i] = turn(path.previous[i]);
        }
        placed = {current, previous};
      }
      plan = Scan::plan_motion<W>(canvas, rotated_mesh, placed, bound, ripples,
                                  camera, scratch_arena_b, scratch_arena_b);
    }
    HS_PROFILE(hk_mesh_scan);
    Scan::deform_planned<W, H>(canvas, rotated_mesh, plan, &placed, ripples,
                               camera, scratch_arena_b, bound,
                               [&]() HS_HOT_INLINE { scan(rotated_mesh); });
  }

  /**
   * @brief scan_path() for a mesh whose vertices move along the arcs from
   *        their previous endpoint.
   * @tparam ScanFn As scan_path() takes it.
   * @param canvas Target canvas to draw into.
   * @param mesh Source mesh in model space at the current endpoint.
   * @param previous The mesh's vertices at the previous endpoint, index for
   *        index, or null when they hold.
   * @param state_moves Whether the scan's per-column shading state moves.
   * @param scan Scans the rotated mesh into the canvas.
   */
  template <typename ScanFn>
  HS_FLASH_MEMBER void scan_mesh(Canvas &canvas, const MeshState &mesh,
                                 const math::Vector *previous, bool state_moves,
                                 ScanFn &&scan) {
    scan_path(canvas, mesh, {mesh.vertices.data(), previous}, state_moves,
              scan);
  }

  /**
   * @brief scan_path() for a leg frame's swept mesh.
   * @tparam ScanFn As scan_path() takes it.
   * @param canvas Target canvas to draw into.
   * @param mesh Compiled swept mesh in model space.
   * @param sh The leg's shading for the frame.
   * @param scan Scans the rotated mesh into the canvas.
   */
  template <typename ScanFn>
  HS_FLASH_MEMBER void scan_mesh(Canvas &canvas, const MeshState &mesh,
                                 const Animation::OpLeg::Shading &sh,
                                 ScanFn &&scan) {
    scan_path(canvas, mesh, Scan::ModelPath::of(mesh.vertices.data(), sh),
              sh.previous_weight != sh.weight, scan);
  }

  /**
   * @brief Camera-rotates and rasterizes one mesh, coloring each face by its
   * topology class and shading edges by distance; each column sees the camera
   * and the mesh at its sweep time.
   * @param canvas Target canvas to draw into.
   * @param mesh Source mesh in model space, carrying its per-face topology
   * classes.
   * @param star_by_slot Resolved palette LUT per class slot for star faces
   * (emission index < node_faces); see resolve_hankin_slot_luts.
   * @param strap_by_slot Resolved palette LUT per class slot for strap faces.
   * @param handoff Opening/closing alpha, host-rim blend and strap crossfade
   * weights at both frame endpoints; each column shades at its sweep time
   * between them.
   * @param previous_vertices The mesh's vertices at the previous endpoint, or
   * null when they hold.
   * @details At either angle-0 bookend the straps are zero-area, so the
   * star-face bookend stays bitwise exact.
   */
  void draw_mesh(Canvas &canvas, const MeshState &mesh,
                 const BakedPalette *const (&star_by_slot)[NUM_PALETTES],
                 const BakedPalette *const (&strap_by_slot)[NUM_PALETTES],
                 const FrameHandoff &handoff = {},
                 const math::Vector *previous_vertices = nullptr) {
    if (mesh.vertices.is_empty())
      return;
    HS_PROFILE(hk_draw_mesh);

    // The scanned mesh borrows the source's per-face classes.
    const uint16_t *topology = mesh.get_topology_data();
    const size_t topology_faces = mesh.get_topology_size();
    HS_CHECK(topology_faces == mesh.num_faces(),
             "Hankin topology must cover every face");

    const size_t star_faces = node_faces;
    const ShapeWeights &weights = handoff.current;
    const ShapeWeights &previous = handoff.previous;
    const float strap_rim_blend =
        fminf(weights.strap_open, weights.strap_close);
    const float previous_strap_rim_blend =
        fminf(previous.strap_open, previous.strap_close);
    const float strap_alpha = weights.strap_open * weights.strap_terminal;
    const float previous_strap_alpha =
        previous.strap_open * previous.strap_terminal;
    const bool crossfading =
        handoff.strap_blend < 1.0f || handoff.previous_strap_blend < 1.0f;

    // Face-hoisted: the class palette, its counterpart and the
    // intensity/inradius gradient scale resolve once per face.
    FacePaletteShader fragment_shader;
    auto select_face = [&](size_t fi, float size) HS_FLASH_MEMBER {
      const int cls = static_cast<int>(topology[fi]);
      const int slot = MeshPaletteBank::slot_of(cls);
      fragment_shader.scale =
          size > math::TOLERANCE ? params.intensity / size : 0.0f;
      const bool is_strap = fi >= star_faces;
      fragment_shader.set_palette(is_strap ? strap_by_slot[slot]
                                           : star_by_slot[slot]);
      if (is_strap && crossfading && (strap_blend_mask & (1u << slot)))
        fragment_shader.set_blend(
            &palette_bank.bank.entries[strap_from[slot]].view(),
            &palette_bank.bank.entries[palette_idx[slot]].view(),
            handoff.strap_blend, handoff.previous_strap_blend);
      fragment_shader.set_alpha(is_strap ? strap_alpha : 1.0f,
                                is_strap ? previous_strap_alpha : 1.0f);
      // Cross-fade this face's ramp onto the ramp of the face taking its
      // place, sampled at the same edge distance.
      const float blend = is_strap ? strap_rim_blend : weights.star_close;
      const float previous_blend =
          is_strap ? previous_strap_rim_blend : previous.star_close;
      if (blend < 1.0f || previous_blend < 1.0f) {
        const uint8_t counterpart =
            is_strap ? host_face_palette[fi] : star_rim_palette[fi];
        fragment_shader.set_counterpart(
            &palette_bank.bank.entries[counterpart].view(), blend,
            previous_blend);
      } else {
        fragment_shader.set_counterpart(nullptr, 1.0f);
      }
    };

    scan_mesh(canvas, mesh, previous_vertices, handoff.moves,
              [&](const MeshState &rotated) HS_HOT_INLINE {
                Scan::Mesh::draw_specialized<W, H>(
                    filters, canvas, rotated, fragment_shader, scratch_arena_a,
                    nullptr, select_face);
              });
  }

  /**
   * @brief Camera-rotates and rasterizes a morph frame's swept mesh, shading
   * each face from its pre-blended palette ramp; each column sees the camera,
   * the leg's palette crossfade and the swept mesh at its sweep time.
   * @param canvas Target canvas to draw into.
   * @param mesh Compiled swept mesh (scratch-backed, this frame only).
   * @param shading Per-face blended-ramp table and previous vertices from the
   * OpLeg.
   */
  void draw_conway_mesh(Canvas &canvas, const MeshState &mesh,
                        const Animation::OpLeg::Shading &shading) {
    if (mesh.vertices.is_empty())
      return;
    HS_PROFILE(hk_draw_mesh);
    scan_mesh(canvas, mesh, shading,
              [&](const MeshState &rotated) HS_HOT_INLINE {
                Scan::Mesh::draw_opleg_shading<W, H>(filters, canvas, rotated,
                                                     shading, params.intensity,
                                                     1.0f, scratch_arena_a);
              });
  }

  /**
   * @brief Resolves, per hankin-added face, the palette of the base face it
   * lives inside — the rim it opens from and collapses back onto.
   * @details The host is the base face whose centroid is nearest the
   * rosette's unit centroid at the sweep peak (angle PI_F / 2).
   */
  HS_FLASH_MEMBER void resolve_host_faces() {
    const size_t faces = compiled_hankin.face_counts.size();
    HS_CHECK(faces <= MAX_HANKIN_FACES,
             "HankinSolids: hankin face count exceeds the host-palette table");
    HS_CHECK(faces <= hankin_mesh.topology.size(),
             "HankinSolids: topology classification omitted hankin faces");
    for (size_t j = 0; j < MAX_NODE_FACES; ++j)
      star_rim_palette[j] = NO_RIM;
    // At the sweep peak every rosette is fully open inside its face. Shared
    // vertices do not discriminate: hankin builds on edge midpoints.
    ScratchScope host_guard(scratch_arena_a);
    MeshState open_mesh;
    MeshOps::update_hankin(compiled_hankin, open_mesh, scratch_arena_a,
                           math::PI_F / 2.0f);
    for (size_t f = node_faces; f < faces; ++f) {
      const math::Vector c = MeshOps::face_vertex_sum(open_mesh.vertices.data(),
                                                      open_mesh.faces.data(),
                                                      open_mesh.face_offsets[f],
                                                      open_mesh.face_counts[f])
                                 .normalized();
      size_t best = 0;
      float best_d = 1e9f;
      for (size_t j = 0; j < node_faces; ++j) {
        const math::Vector d = c - node_face_centroid[j];
        const float dsq = math::dot(d, d);
        if (dsq < best_d) {
          best_d = dsq;
          best = j;
        }
      }
      host_face_palette[f] = node_face_palette[best];
      // Rosettes sharing a host share a class; the first one represents them.
      if (star_rim_palette[best] == NO_RIM)
        star_rim_palette[best] = static_cast<uint8_t>(
            palette_idx[MeshPaletteBank::slot_of(hankin_mesh.topology[f])]);
    }
    // A star face with no rosette inside it keeps its own color at the
    // midpoint (it has nothing to dissolve into).
    for (size_t j = 0; j < node_faces; ++j)
      if (star_rim_palette[j] == NO_RIM)
        star_rim_palette[j] = node_face_palette[j];
  }

  /**
   * @brief Schedules one interlace-angle sweep plus the sprite that
   * re-evaluates and draws the mesh each frame.
   * @details The sweep starts one frame after the sprite and the sprite runs
   * one frame longer, so the first and last draws render the exact angle-0
   * bookends. Both share the pause flag.
   */
  HS_FLASH_MEMBER void start_hankin_cycle() {
    hankin_cycle_frame = 0;
    drawn_cycle.reset();
    drawn_angle.reset();
    manual_angle = false;
    drawn_manually = false;
    sweep_angle = params.hankin_angle;
    swept_idx = palette_idx;
    std::fill(std::begin(swept_used), std::end(swept_used), false);
    for (const auto topology : hankin_mesh.topology)
      swept_used[MeshPaletteBank::slot_of(topology)] = true;
    timeline.add_pausable(2,
                          Animation::Mutation(params.hankin_angle, sweep_wave(),
                                              HANKIN_SWEEP_FRAMES,
                                              math::ease_linear,
                                              {.repeat = false})
                              .then([this]() {
                                // Pin exact zero for device libm and fast-math.
                                params.hankin_angle = 0.0f;
                                this->start_morph_cycle();
                              }),
                          &anims_paused);

    // Snapshot the angle-independent counts.
    hankin_vertex_count = compiled_hankin.static_vertices.size() +
                          compiled_hankin.dynamic_instructions.size();
    hankin_face_count = compiled_hankin.face_counts.size();
    timeline.add_pausable(
        0,
        Animation::Sprite(
            [this](Canvas &c, float) {
              // update_hankin re-binds against persistent_arena every
              // frame; unchanged counts reuse the blocks in place.
              {
                HS_PROFILE(hk_update_hankin);
                MeshOps::update_hankin(compiled_hankin, hankin_mesh,
                                       persistent_arena, params.hankin_angle);
              }
              HS_CHECK(hankin_mesh.vertices.size() == hankin_vertex_count &&
                           hankin_mesh.face_counts.size() == hankin_face_count,
                       "HankinSolids: per-frame mesh counts changed; the "
                       "persistent re-bind would grow the arena");
              const int cycle_frame = hankin_cycle_frame;
              if (!anims_paused) {
                ++hankin_cycle_frame;
                sweep_angle = params.hankin_angle;
                manual_angle = false;
              }
              const int previous_frame = record_cycle_draw(cycle_frame);
              const float previous_angle =
                  drawn_angle.start(params.hankin_angle);
              const bool previous_manual =
                  drawn_angle.initialized && !Spacetime::flat_surface()
                      ? drawn_manually
                      : manual_angle;
              drawn_angle.capture(params.hankin_angle);
              drawn_manually = manual_angle;
              FrameHandoff handoff = frame_handoff(cycle_frame, previous_frame);
              if (manual_angle) {
                handoff.current = manual_shape_weights(params.hankin_angle);
                handoff.strap_blend = 1.0f;
              }
              if (previous_manual) {
                handoff.previous = manual_shape_weights(previous_angle);
                handoff.previous_strap_blend = 1.0f;
              }
              handoff.moves |= previous_angle != params.hankin_angle;
              // Blended strap LUTs and the previous endpoint's mesh live in
              // scratch_b for this frame only.
              ScratchScope blend_guard(scratch_arena_b);
              BakedPalette blended[NUM_PALETTES];
              const BakedPalette *star_by_slot[NUM_PALETTES];
              const BakedPalette *strap_by_slot[NUM_PALETTES];
              resolve_hankin_slot_luts(manual_angle ? STRAP_BLEND_FRAMES
                                                    : cycle_frame,
                                       handoff.moves, blended, star_by_slot,
                                       strap_by_slot, scratch_arena_b);
              PolyMesh drawn;
              if (previous_angle != params.hankin_angle) {
                HS_PROFILE(hk_update_hankin);
                MeshOps::update_hankin(compiled_hankin, drawn, scratch_arena_b,
                                       previous_angle);
              }
              // Collapse points: strap birth at the opening bookend, strap
              // close at the closing one, star close at the midpoint.
              draw_mesh(c, hankin_mesh, star_by_slot, strap_by_slot, handoff,
                        drawn.vertices.is_empty() ? nullptr
                                                  : drawn.vertices.data());
            },
            HANKIN_SWEEP_FRAMES + 1),
        &anims_paused);
  }

  /**
   * @brief Picks a fresh destination when the walk has reached its current
   * one, takes the next graph edge toward it, reconciles the held seed, and
   * schedules the OpLeg.
   */
  HS_FLASH_MEMBER void start_morph_cycle() {
    using namespace ConwayGraph;
#ifdef HS_PROFILE_ORDERED_CYCLE
    cur_edge = pick_next_edge_ordered(leg_counter++);
    dest = static_cast<uint8_t>(edge_other_end(cur_edge, node));
#else
    if (node == dest)
      dest = static_cast<uint8_t>((dest + 1) % NUM_NODES);
    cur_edge = next_edge_toward(node, dest, 0);
#endif
    const EdgeSpec &e = EDGES[cur_edge];
    HS_CHECK(edge_touches(cur_edge, node),
             "HankinSolids: picked graph edge does not touch the current node");
    reverse = (e.to_node == node);

    SeedFix fix;
    const int reconciled =
        reconciled_seed_identity(cur_edge, node, seed_identity, fix);
    HS_CHECK(fix != SeedFix::INVALID,
             "HankinSolids: no seed reconciliation for the picked edge");
    if (fix == SeedFix::DUAL_SWAP) {
      // Ambo crossover: ambo(dual(seed)) == ambo(seed), so the swap is
      // pixel-invisible at the displayed t = 0.5 form.
      HS_CHECK(node == CUBOCTAHEDRON || node == ICOSIDODECAHEDRON,
               "HankinSolids: dual-swap seed fix outside the ambo "
               "crossover nodes");
      hs::generate(persistent_arena, [&](Arena &target, Arena &a, Arena &b) {
        seed_base =
            Solids::finalize_solid(MeshOps::dual(seed_base, a, b), target);
      });
      seed_identity = static_cast<uint8_t>(reconciled);
    } else if (fix == SeedFix::REGEN_TETRA) {
      // Reverse family bridge: the held octa/icosa was derived from the
      // registry tetrahedron, so regenerating that tetrahedron is frame-exact.
      HS_CHECK(node == OCTAHEDRON || node == ICOSAHEDRON,
               "HankinSolids: tetra regeneration outside the reverse family "
               "bridge");
      hs::generate(persistent_arena, [&](Arena &target, Arena &a, Arena &b) {
        seed_base =
            Solids::finalize_solid(Solids::Platonic::tetrahedron(a, b), target);
      });
      seed_identity = static_cast<uint8_t>(reconciled);
    }
    HS_CHECK(fix == SeedFix::DERIVE_AMBO || seed_identity == e.seed_solid,
             "HankinSolids: leg seed identity mismatch");

    Animation::OpLeg::PaletteHandoff handoff{
        .bank = &palette_bank.bank,
        .prev_face_palette = node_face_palette,
        .prev_faces = node_faces,
        .prev_face_centroid = node_face_centroid};

    // The closing bookend displays one palette per hankin star-face class,
    // so the leg's color targets key on the arrival node's classification.
    uint16_t arrival_topo[MAX_NODE_FACES];
    size_t arrival_faces = 0;
    {
      ScratchScope ba(scratch_arena_a);
      ScratchScope bb(scratch_arena_b);
      PolyMesh arrival = node_mesh_at(seed_base, e, !reverse, scratch_arena_b,
                                      scratch_arena_a);
      arrival_faces = arrival.face_counts.size();
      HS_CHECK(arrival_faces <= MAX_NODE_FACES,
               "HankinSolids: arrival mesh exceeds the bookend topology "
               "capacity");
      CompiledHankin ch;
      MeshOps::compile_hankin(arrival, ch, scratch_arena_b, scratch_arena_a);
      MeshState hk;
      MeshOps::update_hankin(ch, hk, scratch_arena_b, 0.0f);
      // One arena serves classify's scratch and output (LIFO-stacked scopes).
      MeshOps::classify_faces_by_topology(hk, scratch_arena_a, scratch_arena_a,
                                          scratch_arena_a);
      for (size_t f = 0; f < arrival_faces; ++f)
        arrival_topo[f] = hk.topology[f];
    }
    Animation::OpLeg::BookendClasses bookend{.topology = arrival_topo,
                                             .faces = arrival_faces};

    ScratchScope sa(scratch_arena_a);
    ScratchScope sb(scratch_arena_b);
    PolyMesh derived;
    if (fix == SeedFix::DERIVE_AMBO)
      derived = MeshOps::ambo(seed_base, scratch_arena_a, scratch_arena_b);
    const PolyMesh &leg_seed =
        fix == SeedFix::DERIVE_AMBO ? derived : seed_base;

    hs::log("Conway leg: '%s' -> '%s'", Solids::simple_registry[node].name,
            Solids::simple_registry[edge_other_end(cur_edge, node)].name);

    Animation::OpLeg anim(leg_seed,
                          Animation::OpLeg::EdgeSweepSpec{
                              .edge = &e,
                              .reverse = reverse,
                              .sweep_frames = SWEEP_FRAMES,
                              .settle_frames = e.settle ? SETTLE_FRAMES : 0},
                          persistent_arena, draw_conway_fn, handoff, bookend);
    pending_landing = &anim.landing();
    timeline.add_required(
        0, std::move(anim).then([this]() { this->finish_morph_cycle(); }),
        &anims_paused);
  }

  /**
   * @brief Leg completion: clean-endpoint swap, reseed, hankin rebuild from
   * the arrived mesh, forward palette mapping, compaction, then a hankin
   * sweep at the destination or the next leg toward it.
   */
  HS_FLASH_MEMBER void finish_morph_cycle() {
    using namespace ConwayGraph;
    const EdgeSpec &e = EDGES[cur_edge];
    const Animation::OpLeg::Landing &landing = *pending_landing;
    const bool arrived_at_to = !reverse;
    const uint8_t arrived = arrived_at_to ? e.to_node : e.from_node;

    node = arrived;
    hs::log("Loading shape: '%s'", Solids::simple_registry[node].name);

    // Built from the held seed so bridge arrivals keep the walk's
    // orientation.
    hs::generate(persistent_arena, [&](Arena &target, Arena &a, Arena &b) {
      PolyMesh base = node_mesh_at(seed_base, e, arrived_at_to, a, b);
      if (adopts_seed(e, arrived, arrived_at_to)) {
        // Family bridge: the arrived solid becomes the new family seed.
        seed_base = Solids::finalize_solid(base, target);
        seed_identity = node;
      }
      record_node_faces(base);

      compiled_hankin = CompiledHankin();
      MeshOps::compile_hankin(base, compiled_hankin, target, a);
      hankin_mesh.clear();
      MeshOps::update_hankin(compiled_hankin, hankin_mesh, target, 0.0f);
    });
    classify_mesh_topology(hankin_mesh);

    // Forward palette mapping: base faces fill hankin star faces 1:1
    // (emission identity), so each populated slot carries the leg's landed
    // palette verbatim; only newborn (rosette-only) slots take fresh shuffles.
    HS_CHECK(node_faces <= landing.faces,
             "HankinSolids: landed face count is short of the node base mesh");
    MeshPaletteBank::shuffle_indices(palette_idx);
    bool slot_mapped[NUM_PALETTES] = {};
    for (size_t f = 0; f < node_faces; ++f) {
      HS_CHECK(landing.topology[f] == hankin_mesh.topology[f],
               "HankinSolids: arrival classification drifted across the leg");
      int slot = MeshPaletteBank::slot_of(hankin_mesh.topology[f]);
      if (!slot_mapped[slot]) {
        slot_mapped[slot] = true;
        palette_idx[slot] =
            landing.to_palette[MeshPaletteBank::slot_of(landing.topology[f])];
      }
    }
    land_palettes(swept_idx, swept_used);
    pending_landing = nullptr;

    // Bookend-out: the next cycle's first drawn sample is exactly angle 0.
    params.hankin_angle = 0.0f;

    {
      // Survivors split across the scratch pair: scratch_b holds the two
      // largest (compiled hankin + palette bank), scratch_a the rest.
      Persist<CompiledHankin> ph(compiled_hankin, scratch_arena_b,
                                 persistent_arena);
      Persist<MeshState> pf(hankin_mesh, scratch_arena_a, persistent_arena);
      Persist<MeshPaletteBank> pp(palette_bank, scratch_arena_b,
                                  persistent_arena);
      Persist<PolyMesh> ps(seed_base, scratch_arena_a, persistent_arena);
      reset_persistent_arena();
    }

    MeshOps::update_hankin(compiled_hankin, hankin_mesh, persistent_arena,
                           params.hankin_angle);
    if (node != dest) {
      start_morph_cycle();
      return;
    }
    start_hankin_cycle();
  }

  MeshState hankin_mesh; /**< The single on-screen mesh (hankin form). */
  CompiledHankin compiled_hankin; /**< Active during the hankin cycle. */
  PolyMesh seed_base;             /**< Held Platonic seed of the graph walk. */
  std::array<int, NUM_PALETTES> palette_idx = {}; /**< Class slot -> palette. */
  std::array<int, NUM_PALETTES> strap_from =
      {}; /**< Per-slot crossfade origin palette for the current cycle's
             opening window (equals palette_idx on unarmed slots). */
  std::array<int, NUM_PALETTES> swept_idx =
      {}; /**< Slot -> palette assignment the last hankin sweep displayed. */
  bool swept_used[NUM_PALETTES] = {}; /**< Slots the last hankin sweep put on
                                         screen. */
  uint8_t strap_blend_mask = 0;       /**< Bit s: slot s's strap faces crossfade
                                    this cycle. */
  static_assert(NUM_PALETTES <= 8,
                "strap_blend_mask holds one bit per palette slot; widen it "
                "before growing the palette bank past 8");
  int hankin_cycle_frame = 0; /**< Sprite draws since the opening bookend
                                    of the active hankin cycle. */
  Spacetime::Retained<int> drawn_cycle;   ///< Last Hankin sprite cycle frame.
  Spacetime::Retained<float> drawn_angle; ///< Last drawn interlace angle.
  float sweep_angle = 0.0f;    ///< Latest sweep-driven interlace angle.
  bool manual_angle = false;   ///< Paused angle written by a parameter edit.
  bool drawn_manually = false; ///< Last draw used manual-angle shading.

  uint8_t node_face_palette[MAX_NODE_FACES] =
      {}; /**< Displayed palette per node base face. */
  uint8_t star_rim_palette[MAX_NODE_FACES] =
      {}; /**< Per star face, the palette of the rosettes hosted inside it —
             the rim color it dissolves into at the sweep's midpoint. */
  uint8_t host_face_palette[MAX_HANKIN_FACES] =
      {}; /**< Per hankin-added face, the palette of the base face it lives
             inside — the rim color it collapses onto. */
  math::Vector node_face_centroid[MAX_NODE_FACES] =
      {};                /**< Unit centroid per node base face (geometric
                             palette provenance). */
  size_t node_faces = 0; /**< Face count of the current node's base mesh. */

  uint8_t node = 0;          /**< Current graph node (simple-registry index). */
  uint8_t seed_identity = 0; /**< Platonic solid seed_base represents. */
  int cur_edge = -1;         /**< Edge of the last (or in-flight) leg. */
  bool reverse = false;      /**< In-flight leg runs to_node -> from_node. */
  uint8_t dest = 0; /**< Node the walk is routing to for its next sweep. */
#ifdef HS_PROFILE_ORDERED_CYCLE
  uint32_t leg_counter = 0; /**< Leg count (ordered-cycle picks). */
#endif
  const Animation::OpLeg::Landing *pending_landing =
      nullptr; /**< In-flight leg's arrival data (leg-arena backed). */

  size_t hankin_vertex_count =
      0; /**< Expected per-frame vertex count for the active cycle. */
  size_t hankin_face_count =
      0; /**< Expected per-frame face count for the active cycle. */

  /**
   * @brief Draw callback for morph frames.
   * @details Held as a member for stable FunctionRef lifetime.
   */
  Fn<void(Canvas &, MeshState &, const Animation::OpLeg::Shading &), 8>
      draw_conway_fn{
          [this](Canvas &c, MeshState &m, const Animation::OpLeg::Shading &sh) {
            draw_conway_mesh(c, m, sh);
          }};

  /**
   * @brief User-adjustable rendering parameters.
   */
  struct Params {
    float intensity = 1.2f;    /**< Edge-distance shading gain. */
    float hankin_angle = 0.0f; /**< Interlace angle in radians. */
  } params;

  /** @brief GUI parameter descriptions, in registration order.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        Control::Field<Params, float>{.id = "intensity",
                                      .member = &Params::intensity,
                                      .name = "Intensity",
                                      .spec = {.min = 0.0f, .max = 5.0f}},
        Control::Field<Params, float>{
            .id = "hankin_angle",
            .member = &Params::hankin_angle,
            .name = "Angle",
            .spec = {.min = 0.0f, .max = math::PI_F / 2.0f, .animated = true}}};
  }

  math::Orientation<> orientation; /**< Current camera orientation. */
  FastNoiseLite noise;    /**< Noise source driving the orientation walk. */
  Timeline timeline;      /**< Schedules sweeps, sprites, and morphs. */
  Pipeline<W, H> filters; /**< Per-pixel filter pipeline applied on draw. */
};
