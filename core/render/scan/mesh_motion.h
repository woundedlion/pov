/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/**
 * @file mesh_motion.h
 * @brief Capture-time motion planning for a mesh draw whose vertices move
 *        along a model path under optional ripples.
 */
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include "core/animation/animation.h"
#include "core/animation/ripple_motion.h"
#include "core/animation/transformer.h"
#include "core/render/scan/mesh.h"

namespace Scan {

/** @brief A ripple pool with no ripples. */
struct NoRipples {
  /** @return 0. */
  int active_count() const { return 0; }
  /**
   * @brief Never called; a pool with no active ripples has no parameters.
   * @return Default parameters.
   */
  const Animation::RippleParams &active_params(int) const { return NONE; }

private:
  inline static const Animation::RippleParams NONE{};
};

/** @brief A draw's camera at the current endpoint. */
struct EndpointCamera {
  math::Quaternion q; ///< The orientation's current rotation.
  bool turns = true;  ///< False for a path already in camera space.

  /**
   * @brief Captures an orientation's current rotation.
   * @tparam CAPACITY History capacity of the orientation.
   * @param orientation The draw's orientation.
   */
  template <int CAPACITY>
  HS_HOT_INLINE explicit EndpointCamera(
      const math::Orientation<CAPACITY> &orientation)
      : q(orientation.get()) {}

  /** @return A camera for a path already in camera space. */
  HS_HOT_INLINE static EndpointCamera none() { return EndpointCamera(); }

  /**
   * @param v A path vector.
   * @return @p v in camera space, as math::Orientation::orient() turns it.
   */
  HS_HOT_INLINE math::Vector operator()(const math::Vector &v) const {
    return turns ? math::rotate(v, q) : v;
  }

private:
  HS_HOT_INLINE EndpointCamera() : turns(false) {}
};

/**
 * @brief Where a draw's model-space vertices stand over the frame.
 * @details Endpoint vertices are unit length.
 */
struct ModelPath {
  const math::Vector *current = nullptr;  ///< At the current endpoint.
  const math::Vector *previous = nullptr; ///< At the previous endpoint.
  /** Shading whose leg moves the model vertex by vertex, or null. */
  const Animation::OpLeg::Shading *leg = nullptr;
  /// At the current endpoint, packed, in place of current.
  const math::Snorm3 *packed = nullptr;

  /**
   * @brief The path of a leg frame's drawn mesh.
   * @param current The mesh's vertices at the current endpoint.
   * @param sh The leg's shading for the frame.
   * @return Along the leg when it moves vertex by vertex, else from its
   *         previous vertices.
   */
  static ModelPath of(const math::Vector *current,
                      const Animation::OpLeg::Shading &sh) {
    return {current, sh.previous_vertices, sh.leg ? &sh : nullptr};
  }

  /** @return Whether the model moves over the frame. */
  bool moves() const { return leg || previous; }

  /** @brief One fraction of the frame, with the leg's parameter there. */
  struct Moment {
    float u = 0.0f; ///< Frame fraction; 0 and 1 are the endpoints.
    float k = 0.0f; ///< The leg's sweep parameter at `u`; 0 without a leg.
  };

  /**
   * @brief A fraction of the frame, resolved for at().
   * @param u Frame fraction; past either endpoint the model continues
   *        along its path, holding at a leg's own ends.
   * @return The moment.
   */
  Moment moment(float u) const {
    return {u, leg ? leg->parameter_at(u) : 0.0f};
  }

  /**
   * @brief A model vertex at a moment of the frame.
   * @param i Vertex index.
   * @param m The moment, as moment() gives it.
   * @return The vertex on its leg's path, normalized-lerped from
   * `previous`, or `current` when the model holds.
   */
  HS_HOT_INLINE math::Vector at(size_t i, const Moment &m) const {
    if (leg)
      return leg->vertex_at_parameter(i, m.k);
    const math::Vector now = packed ? packed[i].decode() : current[i];
    if (previous)
      return (previous[i] + (now - previous[i]) * m.u).normalized();
    return now;
  }

  /**
   * @brief A model vertex at its capture fraction.
   * @param i Vertex index.
   * @param u Frame fraction.
   * @return Vertex on the model path.
   */
  HS_HOT_INLINE math::Vector at(size_t i, float u) const {
    return at(i, moment(u));
  }
};

/**
 * @brief Bound on how far a pool's active ripples move any point over the
 *        frame.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @param ripples The pool.
 * @return Radians.
 */
template <typename Pool>
HS_HOT_FLASH_MEMBER float ripple_arc(const Pool &ripples) {
  float arc = 0.0f;
  for (int k = 0; k < ripples.active_count(); ++k)
    arc += ripples.active_params(k).step_arc();
  return arc;
}

/**
 * @brief Maximum displacement from the undeformed model over capture times.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @param ripples The pool deforming the model.
 * @param motion motion_bound() of the draw.
 * @return Angular displacement in radians.
 */
template <typename Pool>
HS_HOT_FLASH_MEMBER float visibility_reach(const Pool &ripples, float motion) {
  float reach = 2.0f * fmaxf(motion - ripple_arc(ripples), 0.0f);
  for (int k = 0; k < ripples.active_count(); ++k) {
    const auto &p = ripples.active_params(k);
    reach += fmaxf(fabsf(p.amplitude), fabsf(p.previous_amplitude)) +
             fabsf(p.amplitude - p.previous_amplitude);
  }
  return reach;
}

/**
 * @brief Bound on how far a mesh draw's vertices move over the frame.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @param path The draw's model path.
 * @param count Number of vertices.
 * @param ripples The pool deforming the model.
 * @return Radians; the ripples' bound plus the model's largest motion.
 */
template <typename Pool>
HS_HOT_FLASH_MEMBER float motion_bound(const ModelPath &path, size_t count,
                                       const Pool &ripples) {
  float min_cos = 1.0f;
  if (path.moves()) {
    const auto start = path.moment(0.0f);
    const auto end = path.moment(1.0f);
    for (size_t i = 0; i < count; ++i)
      min_cos = fminf(min_cos, math::dot(path.at(i, start), path.at(i, end)));
  }
  return ripple_arc(ripples) + acosf(hs::clamp(min_cos, -1.0f, 1.0f));
}

/// Arc, radians, of one unit of a vertex's recorded model motion.
inline constexpr float MOTION_UNIT = math::PI_F / 65535.0f;

/**
 * @brief Flags the vertices the model or an active ripple's last step can
 *        move.
 * @tparam W Canvas width in pixels.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @param path The draw's model path.
 * @param count Number of vertices.
 * @param leg_arc The model's largest motion (radians).
 * @param moving Receives 1 for each vertex the model moves more than
 *        HELD_VERTEX_ARC, or that stands within @p leg_arc of a moving
 *        ripple's swept band; 0 for the others.
 * @param motion Receives each vertex's model motion over the frame, in
 *        MOTION_UNIT arcs rounded up.
 * @param arena Arena holding the bands for the call.
 * @param visible Per-vertex board visibility bits, or null.
 * @param ripples The pool deforming the model.
 * @details A vertex outside every band is left in place by each ripple in
 * turn.
 */
template <int W, typename Pool>
HS_HOT_FLASH_MEMBER void
flag_moving(const ModelPath &path, size_t count, float leg_arc, uint8_t *moving,
            uint16_t *motion, Arena &arena, const uint8_t *visible,
            const Pool &ripples) {
  ScratchScope scope(arena);
  int band_count = 0;
  const RippleMotion::RippleBand *bands =
      RippleMotion::ripple_bands(ripples, leg_arc, arena, band_count);
  const float held_cos = cosf(HELD_VERTEX_ARC<W>);
  const auto start = path.moment(0.0f);
  const auto end = path.moment(1.0f);
  for (size_t i = 0; i < count; ++i) {
    if (!mesh_visible(visible, i)) {
      moving[i] = 0;
      motion[i] = 0;
      continue;
    }
    const math::Vector model = path.at(i, end);
    bool moves = false;
    motion[i] = 0;
    if (path.moves()) {
      const float c = math::dot(path.at(i, start), model);
      motion[i] = static_cast<uint16_t>(
          fminf(ceilf(cosine_arc(c) * (1.0f / MOTION_UNIT)), 65535.0f));
      moves = c < held_cos;
    }
    for (int b = 0; b < band_count && !moves; ++b)
      moves = bands[b].holds(model);
    moving[i] = moves;
  }
}

#if HS_ENABLE_TEST_HOOKS
/** @brief Host work counts for planned mesh motion. */
struct MeshMotionCounters {
  size_t passes = 0;         ///< capture_position() evaluations.
  size_t candidates = 0;     ///< Ripple bands visited.
  size_t interpolations = 0; ///< Ripple samples interpolated.
};
/** @brief Instrumentation for the current mesh motion measurement. */
inline MeshMotionCounters mesh_motion_counters;
/// capture_position() takes the uncached ripple loop.
inline bool mesh_motion_reference = false;
#endif

/** @brief Ripple capture counters for MeshMotionCounters. */
struct MotionRippleCounters {
  /** @brief Counts a visited ripple band. */
  static void candidate() {
#if HS_ENABLE_TEST_HOOKS
    ++mesh_motion_counters.candidates;
#endif
  }
  /** @brief Counts an interpolated ripple sample. */
  static void interpolated() {
#if HS_ENABLE_TEST_HOOKS
    ++mesh_motion_counters.interpolations;
#endif
  }
};

/** @brief One active ripple's capture state in a MotionPlan. */
using MotionRipple = RippleMotion::MotionRipple<MotionRippleCounters>;

/** @brief Vertex deformation state of one mesh draw. */
struct MotionPlan {
  bool active = false;            ///< Whether vertices deform.
  uint8_t *moving = nullptr;      ///< Nonzero per moving vertex.
  uint16_t *start = nullptr;      ///< Moving vertices' columns at the
                                  ///< frame's start (vertex_column()).
  uint16_t *columns = nullptr;    ///< Per-face seeing columns.
  MotionRipple *during = nullptr; ///< One per active ripple.
};

/** @brief Last frame's endpoint vertices, turned to the current camera. */
struct EndpointStart {
  const math::Snorm3 *vertices; ///< Camera-space endpoints, placed ones only.
  const uint8_t *visible;       ///< Bit per vertex the last frame placed.
  const uint16_t *ranks;        ///< Placed vertices before each byte of bits.
  size_t stored;                ///< Entries in vertices.
  math::Quaternion turn;        ///< From the last frame's camera to this one.
  math::Quaternion camera{};    ///< Last frame's camera.
  std::span<const Animation::RippleWave> waves{}; ///< Last frame's ripples.

  /** @brief Orients recorded and replayed endpoints with identical rounding.
   * @param model Ripple-displaced model vertex.
   * @param camera Endpoint rotation.
   * @return Vertex in the recorded camera. */
  HS_O3_FN HS_NOINLINE_NOCLONE static math::Vector
  orient(const math::Vector &model, const math::Quaternion &camera) {
    return math::rotate(model, camera);
  }

  /** @brief Packs a unit endpoint, rounding ties away from zero.
   * @param v Endpoint in the recorded camera.
   * @return Packed direction. */
  HS_HOT_INLINE static math::Snorm3 pack(const math::Vector &v) {
    const auto component = [](float c) HS_HOT_INLINE {
      return static_cast<int16_t>(c * math::Snorm3::SCALE +
                                  (c < 0.0f ? -0.5f : 0.5f));
    };
    return {component(v.x), component(v.y), component(v.z)};
  }

  /** @brief Replays a missing endpoint in the recorded camera.
   * @param model Undeformed model vertex.
   * @return Packed direction in the recorded camera. */
  HS_O3_FN HS_NOINLINE_NOCLONE math::Snorm3 replay(math::Vector model) const {
    for (const auto &wave : waves)
      model = RippleKernel::transform(model, wave);
    return pack(orient(model, camera));
  }

  /**
   * @brief A vertex's start, when the last frame recorded it.
   * @param i Vertex index.
   * @param start Receives the packed vertex in the recorded camera.
   * @return Whether @p start was filled.
   */
  HS_HOT_INLINE bool at(size_t i, math::Snorm3 &start) const {
    const unsigned bits = visible[i / 8], bit = 1u << (i % 8);
    if (!(bits & bit))
      return false;
    const size_t rank = ranks[i / 8] + std::popcount(bits & (bit - 1));
    if (rank >= stored)
      return false;
    start = vertices[rank];
    return true;
  }
};

/**
 * @brief One mesh draw's endpoint vertices, kept across a frame so the next
 *        plan_motion() turns them to its camera in place of evaluating each
 *        vertex at the frame's start.
 * @details Serves a draw whose model path holds still. A frame's start is the
 * last frame's endpoint when the same owner drew the same vertices one frame
 * ago and every active ripple stepped from the wave recorded then. Endpoints
 * are packed to snorm16, well inside HELD_VERTEX_ARC once renormalized. The
 * record takes its block from the arena's free bytes when first needed and
 * holds as many placed vertices as the block fits. Missing vertices replay
 * the same waves, camera and packing as the recorded endpoints.
 */
struct EndpointHistory {
  static constexpr int MAX_RIPPLES = 8; ///< Most ripples a record holds.

  /** @brief Forgets the block; call when its arena resets. */
  void release() {
    block = nullptr;
    owner = nullptr;
  }

  /**
   * @brief The last frame's endpoints, when they are this frame's start.
   * @tparam Pool Ripple pool exposing active_count() and active_params().
   * @param who The draw's identity.
   * @param vertex_count The draw's vertex count.
   * @param frame The current frame's number.
   * @param ripples The pool deforming the draw, stepped to the current frame.
   * @param camera The draw's camera at the current endpoint.
   * @param arena The arena record() took the block from.
   * @param start Receives a view valid until the next record or release.
   * @return Whether @p start was filled.
   */
  template <typename Pool>
  HS_HOT_FLASH_MEMBER bool
  start_of(const void *who, size_t vertex_count, uint32_t frame,
           const Pool &ripples, const EndpointCamera &camera,
           const Arena &arena, EndpointStart &start) const {
    if (!held(arena) || owner != who || count != vertex_count ||
        frame != recorded + 1 || ripples.active_count() != ripple_count)
      return false;
    for (int k = 0; k < ripple_count; ++k) {
      const auto &now = ripples.active_params(k);
      const Animation::RippleWave &then = waves[k];
      if (now.previous_phase != then.phase ||
          now.previous_amplitude != then.amplitude || now.decay != then.decay ||
          now.thickness != then.thickness || now.center.x != then.center.x ||
          now.center.y != then.center.y || now.center.z != then.center.z)
        return false;
    }
    start = EndpointStart{vertices(),
                          visible(),
                          block,
                          stored,
                          camera.q * q.inverse(),
                          q,
                          {waves, static_cast<size_t>(ripple_count)}};
    return true;
  }

  /**
   * @brief Records a draw's endpoint vertices for the next frame.
   * @tparam Pool Ripple pool exposing active_count() and active_params().
   * @param who The draw's identity.
   * @param frame The current frame's number.
   * @param endpoint The draw's vertices at the current endpoint, in camera
   *        space, before the scan captures them.
   * @param placed Bit per vertex @p endpoint holds, or null when it holds
   *        them all.
   * @param ripples The pool that deformed @p endpoint.
   * @param camera The draw's camera at the current endpoint.
   * @param arena Arena a first record takes its block from; it must outlive
   *        the draws until release().
   * @param limit Arena offset the block may not pass.
   * @details Another owner's record stands while that owner still draws.
   */
  template <typename Pool>
  HS_HOT_FLASH_MEMBER void record(const void *who, uint32_t frame,
                                  std::span<const math::Vector> endpoint,
                                  const uint8_t *placed, const Pool &ripples,
                                  const EndpointCamera &camera, Arena &arena,
                                  size_t limit) {
    if (owner && owner != who && recorded + 1 >= frame)
      return;
    owner = nullptr;
    if (ripples.active_count() > MAX_RIPPLES || !camera.turns ||
        endpoint.empty() || endpoint.size() > UINT16_MAX)
      return;
    const size_t bytes = (endpoint.size() + 7) / 8;
    const size_t fixed = header_words(endpoint.size());
    if (!held(arena)) {
      block = nullptr;
      const size_t offset = arena.get_offset() + alignof(uint16_t);
      const size_t free_words =
          limit > offset ? (limit - offset) / sizeof(uint16_t) : 0;
      words = std::min(free_words, fixed + 3 * endpoint.size());
      if (words <= fixed)
        return;
      block = arena.allocate_n<uint16_t>(words);
      end = arena.get_offset();
    }
    if (words <= fixed)
      return;
    owner = who;
    count = endpoint.size();
    recorded = frame;
    q = camera.q;
    const size_t room = (words - fixed) / 3;
    math::Snorm3 *const out = vertices();
    uint8_t *const bits = visible();
    size_t rank = 0;
    for (size_t b = 0; b < bytes; ++b) {
      const unsigned byte = placed ? placed[b] : 0xffu;
      bits[b] = static_cast<uint8_t>(byte);
      block[b] = static_cast<uint16_t>(rank);
      const size_t stop = std::min(count, 8 * b + 8);
      for (size_t i = 8 * b; i < stop; ++i) {
        if (!(byte & (1u << (i % 8))))
          continue;
        if (rank < room)
          out[rank] = EndpointStart::pack(endpoint[i]);
        ++rank;
      }
    }
    stored = std::min(rank, room);
    ripple_count = ripples.active_count();
    for (int k = 0; k < ripple_count; ++k)
      waves[k] = ripples.active_params(k);
  }

private:
  /**
   * @param vertex_count Recorded vertex count.
   * @return uint16_t entries ahead of the packed vertices: a rank per byte of
   *         bits, then the bits rounded to words.
   */
  static size_t header_words(size_t vertex_count) {
    const size_t bytes = (vertex_count + 7) / 8;
    return bytes + (bytes + 1) / 2;
  }

  /**
   * @param arena The arena the block came from.
   * @return Whether the block is bound and the arena has not rewound below
   *         its end.
   */
  bool held(const Arena &arena) const {
    return block && arena.get_offset() >= end;
  }

  /** @return The bit per vertex, after the ranks. */
  uint8_t *visible() const {
    return reinterpret_cast<uint8_t *>(block + (count + 7) / 8);
  }

  /** @return The packed vertices, after the bits. */
  math::Snorm3 *vertices() const {
    return reinterpret_cast<math::Snorm3 *>(block + header_words(count));
  }

  uint16_t *block = nullptr;   ///< Ranks, bits, then vertices; null unbound.
  size_t words = 0;            ///< uint16_t entries in block.
  size_t end = 0;              ///< Arena offset just past the block.
  const void *owner = nullptr; ///< The recorded draw, or null.
  size_t count = 0;            ///< Recorded vertex count.
  size_t stored = 0;           ///< Recorded placed vertices.
  uint32_t recorded = 0;       ///< Frame number of the record.
  math::Quaternion q;          ///< Camera of the record.
  Animation::RippleWave waves[MAX_RIPPLES]; ///< Ripples of the record.
  int ripple_count = 0;                     ///< Entries used in waves.
};

/**
 * @brief Evaluates one vertex on its model and ripple paths in camera space.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @tparam Camera Callable mapping a model-space vector to camera space.
 * @param plan Frame's ripple cache and motion selection.
 * @param path Model-space vertex path.
 * @param ripples The pool the plan was made with.
 * @param camera The draw's camera at the current endpoint.
 * @param i Vertex index.
 * @param u Frame fraction.
 * @return Vertex at the requested frame fraction.
 */
template <typename Pool, typename Camera>
HS_HOT_INLINE math::Vector
capture_position(const MotionPlan &plan, const ModelPath &path,
                 const Pool &ripples, const Camera &camera, size_t i, float u) {
#if HS_ENABLE_TEST_HOOKS
  ++mesh_motion_counters.passes;
  if (mesh_motion_reference) {
    math::Vector vertex = path.at(i, u);
    for (int k = 0; k < ripples.active_count(); ++k) {
      const auto &p = ripples.active_params(k);
      auto &during = plan.during[k].params;
      during.phase = p.previous_phase + (p.phase - p.previous_phase) * u;
      during.amplitude =
          p.previous_amplitude + (p.amplitude - p.previous_amplitude) * u;
      ++mesh_motion_counters.candidates;
      ++mesh_motion_counters.interpolations;
      vertex = ripple_params_transform(vertex, during);
    }
    return camera(vertex);
  }
#endif
  math::Vector vertex = path.at(i, u);
  for (int k = 0; k < ripples.active_count(); ++k)
    vertex = plan.during[k].transform(vertex, u);
  return camera(vertex);
}

/**
 * @brief Scans a mesh with its planned model and ripple motion.
 * @tparam W Display width.
 * @tparam H Display height.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @tparam ScanFn Callable () scanning one pass of deform_mesh().
 * @param canvas Canvas with column-time state and no open render-x window
 *        when the plan is active.
 * @param mesh Endpoint mesh, overwritten by the captured vertices.
 * @param plan Frame's ripple cache and motion selection.
 * @param path Model-space vertex path; may be null when the plan is inactive.
 * @param ripples The pool the plan was made with.
 * @param camera The draw's camera at the current endpoint.
 * @param scratch Arena for face selection and vertex placement tables.
 * @param reach Bound on vertex motion in radians.
 * @param scan Scans the mesh with its current vertices and selected faces.
 */
template <int W, int H, typename Pool, typename ScanFn>
HS_HOT_INLINE void deform_planned(Canvas &canvas, MeshState &mesh,
                                  const MotionPlan &plan, const ModelPath *path,
                                  const Pool &ripples,
                                  const EndpointCamera &camera, Arena &scratch,
                                  float reach, ScanFn &&scan) {
  deform_mesh<W, H>(
      canvas, mesh,
      Scan::VertexCapture{.active = plan.active,
                          .columns = plan.columns,
                          .moving = plan.moving,
                          .start = plan.start,
                          .reach = reach},
      scratch,
      [&](size_t i, float u) HS_HOT_INLINE {
        return capture_position(plan, *path, ripples, camera, i, u);
      },
      static_cast<ScanFn &&>(scan));
}

/**
 * @brief Adds the bands one vertex stands in to its path bounds.
 * @param bands The stepping ripples' bands.
 * @param band_count Number of bands.
 * @param model The vertex on its model path at the current endpoint.
 * @param end The deformed vertex at the current endpoint.
 * @param reach Path length bound, raised by each band's step arc.
 * @param bend Chord excursion bound, raised by each band's bend arc.
 */
HS_HOT_INLINE inline void add_band_arcs(const RippleMotion::RippleBand *bands,
                                        int band_count,
                                        const math::Vector &model,
                                        const math::Vector &end, float &reach,
                                        float &bend) {
  // A deformed endpoint can sit outside the band crossed by its model path.
  for (int b = 0; b < band_count; ++b)
    if (bands[b].holds(model) || bands[b].holds(end)) {
      // The same tail holds a vertex whose two positions share a side.
      const int side = bands[b].crest_side(model);
      const bool tail = side != 0 && side == bands[b].crest_side(end);
      reach += tail ? bands[b].tail_step : bands[b].step;
      bend += tail ? bands[b].tail_bend : bands[b].bend;
    }
}

/**
 * @brief Bound on a vertex's excursion from its endpoint over a frame.
 * @param model_arc The vertex's model motion over the frame (radians).
 * @param length Bound on its path's length.
 * @param apart Arc between its endpoints.
 * @param bend Its ripples' summed bend arcs.
 * @return Radians.
 * @details A path of length L between endpoints an arc e apart strays from its
 * end by at most (L + e) / 2. Its rippled part also stays within an eighth of
 * its largest second derivative of the chord between its endpoints: the
 * ripples' bends plus their rotations' cross terms.
 */
HS_HOT_INLINE inline float interior_reach(float model_arc, float length,
                                          float apart, float bend) {
  const float steps = length - model_arc;
  return fminf(0.5f * (length + apart),
               2.0f * model_arc + apart + bend + 0.125f * steps * steps);
}

/**
 * @brief Whether any vertex of a mesh draw moves too far to deform.
 * @tparam W Canvas width in pixels.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @param path The draw's model path.
 * @param count Number of vertices.
 * @param bound motion_bound() of the draw, past MAX_VERTEX_MOTION_PIXELS.
 * @param ripples The pool deforming the model.
 * @param arena Arena holding the ripple state for the call.
 * @return True when a vertex's motion exceeds MAX_VERTEX_MOTION_PIXELS.
 * @details Reads every vertex, whatever the clip sees, so each clip of a frame
 * takes the same answer.
 */
template <int W, typename Pool>
HS_HOT_FLASH_MEMBER bool motion_jumps(const ModelPath &path, size_t count,
                                      float bound, const Pool &ripples,
                                      Arena &arena) {
  const float ripple_bound = ripple_arc(ripples);
  if (ripple_bound == 0.0f)
    return true;
  ScratchScope scope(arena);
  const int waves = ripples.active_count();
  MotionRipple *during = arena.allocate_n<MotionRipple>(waves);
  for (int k = 0; k < waves; ++k) {
    const auto &p = ripples.active_params(k);
    during[k].prepare(p);
    during[k].widen(p);
  }
  const auto deformed = [&](math::Vector vertex, float u) HS_HOT_INLINE {
    for (int k = 0; k < waves; ++k)
      vertex = during[k].transform(vertex, u);
    return vertex;
  };
  int band_count = 0;
  const RippleMotion::RippleBand *bands = RippleMotion::ripple_bands(
      ripples, bound - ripple_bound, arena, band_count);
  // Widened by every displacement, a band also holds each vertex another
  // ripple carries into it.
  int wide_count = 0;
  const RippleMotion::RippleBand *wide = RippleMotion::ripple_bands(
      ripples, visibility_reach(ripples, bound), arena, wide_count);
  constexpr float LIMIT = MAX_VERTEX_MOTION_PIXELS * math::TWO_PI_F / W;
  const float held_cos = cosf(HELD_VERTEX_ARC<W>);
  const auto start_moment = path.moment(0.0f);
  const auto end_moment = path.moment(1.0f);
  for (size_t i = 0; i < count; ++i) {
    const math::Vector model = path.at(i, end_moment);
    math::Vector from = model;
    float model_arc = 0.0f;
    if (path.moves()) {
      from = path.at(i, start_moment);
      model_arc = cosine_arc(math::dot(from, model));
    }
    float length = model_arc;
    float bend = 0.0f;
    add_band_arcs(wide, wide_count, model, model, length, bend);
    if (length <= LIMIT)
      continue;
    const math::Vector end = deformed(model, 1.0f);
    const float c = math::dot(deformed(from, 0.0f), end);
    float reach = cosine_arc(c);
    if (c >= held_cos) {
      length = model_arc;
      bend = 0.0f;
      add_band_arcs(bands, band_count, model, end, length, bend);
      reach = interior_reach(model_arc, length, reach, bend);
    }
    if (reach > LIMIT)
      return true;
  }
  return false;
}

/**
 * @brief Plans the vertex deformation of one mesh draw.
 * @tparam W Canvas width in pixels.
 * @tparam Pool Ripple pool exposing active_count() and active_params().
 * @tparam Camera Callable mapping a model-space vector to camera space.
 * @param canvas Canvas with the frame's column-time state installed.
 * @param mesh The mesh, placed at the current endpoint.
 * @param path The draw's model path.
 * @param bound motion_bound() of the draw.
 * @param ripples The pool deforming the model.
 * @param camera The draw's camera at the current endpoint.
 * @param arena Arena backing the plan's tables for the caller's scope.
 * @param start_arena Arena backing the plan's frame-start columns for the
 *        caller's scope.
 * @param known The last frame's endpoints when they are this frame's start
 *        (EndpointHistory::start_of()), or null; @p path must hold still.
 * @return Inactive with temporal sampling off, when no visible face moves, or
 *         when any vertex, seen or not, moves past MAX_VERTEX_MOTION_PIXELS.
 * @details The faces the clip can see with a moving vertex are picked; any
 * non-held motion among them activates deformation. A picked face whose
 * vertices all move at most HELD_VERTEX_ARC draws once. Swept ripple bands
 * bound the excursion between endpoints. Each candidate vertex is evaluated
 * at the frame's start.
 * The scan captures it from its column there.
 */
template <int W, typename Pool, typename Camera>
HS_HOT_FLASH_MEMBER MotionPlan plan_motion(
    const Canvas &canvas, const MeshState &mesh, const ModelPath &path,
    float bound, const Pool &ripples, const Camera &camera, Arena &arena,
    Arena &start_arena, const EndpointStart *known = nullptr) {
  HS_CHECK(!known || !path.moves(),
           "plan_motion: a recorded start needs a still model path");
  MotionPlan plan;
  if constexpr (std::is_same_v<Pool, NoRipples>) {
    if (!mesh_motion_active<W>(bound))
      return plan;
  } else if (!mesh_motion_possible<W>(bound) ||
             (!mesh_motion_active<W>(bound) &&
              motion_jumps<W>(path, mesh.vertices.size(), bound, ripples,
                              arena)))
    return plan;
  const float leg_arc = bound - ripple_arc(ripples);
  const size_t count = mesh.vertices.size();
  const auto *basis = canvas.column_basis();
  if (basis)
    check_mesh_pass(basis->mesh, mesh.num_faces(), count);
  plan.moving = arena.allocate_n<uint8_t>(count);
  // Each vertex's model motion stands in its start column's place until
  // the vertex's column replaces it.
  plan.start = start_arena.allocate_n<uint16_t>(count);
  flag_moving<W>(path, count, leg_arc, plan.moving, plan.start, arena,
                 basis ? basis->mesh.visible_vertices : nullptr, ripples);
  plan.columns = arena.allocate_n<uint16_t>(2 * mesh.num_faces());
  plan.during = arena.allocate_n<MotionRipple>(ripples.active_count() + 1);
  ScratchScope radii_scope(arena);
  float *radii = arena.allocate_n<float>(mesh.num_faces());
  if (pick_moving_faces<W>(canvas, mesh, plan.moving, bound, plan.columns,
                           radii) == 0)
    return plan;
  HS_CHECK(canvas.column_basis() && canvas.column_basis()->azimuth,
           "mesh motion planning needs the frame's column-time azimuth state");
  for (int k = 0; k < ripples.active_count(); ++k) {
    const auto &p = ripples.active_params(k);
    plan.during[k].prepare(p);
    plan.during[k].widen(p);
  }
  // The stepping ripples' bands, turned with the camera to the scanned
  // mesh.
  int band_count = 0;
  RippleMotion::RippleBand *bands =
      RippleMotion::ripple_bands(ripples, leg_arc, arena, band_count);
  for (int b = 0; b < band_count; ++b)
    bands[b].center = camera(bands[b].center);
  const float held_cos = cosf(HELD_VERTEX_ARC<W>);
  constexpr float COLUMN = math::TWO_PI_F / W;
  float min_cos = 1.0f;
  float interior_arc = 0.0f;
  const auto end_moment = path.moment(1.0f);
  for (size_t i = 0; i < count; ++i) {
    if (!plan.moving[i])
      continue;
    const float model_arc = plan.start[i] * MOTION_UNIT;
    math::Vector start;
    if (!known)
      start = capture_position(plan, path, ripples, camera, i, 0.0f);
    else {
      math::Snorm3 encoded;
      if (!known->at(i, encoded))
        encoded = known->replay(path.at(i, end_moment));
      start = math::rotate(encoded.decode().normalized(), known->turn);
    }
    const math::Vector &end = mesh.vertices[i];
    const float c = math::dot(start, end);
    min_cos = fminf(min_cos, c);
    float reach = model_arc;
    float bend = 0.0f;
    if (band_count != 0) {
      const math::Vector model = camera(path.at(i, end_moment));
      add_band_arcs(bands, band_count, model, end, reach, bend);
      if (c < held_cos) {
        const float apart = cosine_arc(c);
        reach = fmaxf(reach, apart);
        if (bend > 0.0f && reach > apart + COLUMN) {
          // The endpoint span already reserves a column for bend.
          const float excursion = interior_reach(model_arc, reach, apart, bend);
          interior_arc = fmaxf(interior_arc, excursion - COLUMN);
        }
      }
    }
    if (c >= held_cos) {
      if (reach == model_arc) {
        plan.moving[i] = 0;
        continue;
      }
      reach = interior_reach(model_arc, reach, cosine_arc(c), bend);
      if (reach <= HELD_VERTEX_ARC<W>) {
        plan.moving[i] = 0;
        continue;
      }
      interior_arc = fmaxf(interior_arc, reach);
    }
    plan.start[i] = vertex_column(start, *canvas.column_basis(), 0.0f, W);
    plan.moving[i] = vertex_flags(reach);
  }
  const float arc =
      fmaxf(fminf(interior_arc, bound), acosf(hs::clamp(min_cos, -1.0f, 1.0f)));
  if (drop_held_faces(mesh, plan.moving, plan.columns) == 0)
    return plan;
  plan.active = true;
  moving_face_columns<W>(canvas, mesh, arc + COLUMN, plan.columns, radii);
  return plan;
}

} // namespace Scan
