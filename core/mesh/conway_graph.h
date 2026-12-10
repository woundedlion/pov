/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file conway_graph.h
 * @brief ConwayGraph: the transition table and pure walk helpers behind
 *        animated Conway-operator morphs.
 */

#include <algorithm>
#include <cstdint>
#include <iterator>

#include "core/mesh/solids.h"

/**
 * @brief Edge graph for animated Conway-operator transitions between the
 * simple-registry solids.
 * @details A node is a simple-registry solid; an edge is one animated operator
 * sweep between two parameter values on one seed. The edge table, pure walk
 * and seed-reconciliation helpers are constexpr and unit-testable with no
 * effect or animation dependency.
 */
namespace ConwayGraph {

// Node ids are simple-registry indices (Solids::simple_registry order).
/// Node id of the tetrahedron.
inline constexpr uint8_t TETRAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::TETRAHEDRON);
/// Node id of the cube.
inline constexpr uint8_t CUBE = static_cast<uint8_t>(Solids::BaseMesh::CUBE);
/// Node id of the octahedron.
inline constexpr uint8_t OCTAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::OCTAHEDRON);
/// Node id of the dodecahedron.
inline constexpr uint8_t DODECAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::DODECAHEDRON);
/// Node id of the icosahedron.
inline constexpr uint8_t ICOSAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::ICOSAHEDRON);
/// Node id of the truncated tetrahedron.
inline constexpr uint8_t TRUNCATED_TETRAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::TRUNCATED_TETRAHEDRON);
/// Node id of the cuboctahedron.
inline constexpr uint8_t CUBOCTAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::CUBOCTAHEDRON);
/// Node id of the truncated cube.
inline constexpr uint8_t TRUNCATED_CUBE =
    static_cast<uint8_t>(Solids::BaseMesh::TRUNCATED_CUBE);
/// Node id of the truncated octahedron.
inline constexpr uint8_t TRUNCATED_OCTAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::TRUNCATED_OCTAHEDRON);
/// Node id of the rhombicuboctahedron.
inline constexpr uint8_t RHOMBICUBOCTAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::RHOMBICUBOCTAHEDRON);
/// Node id of the truncated cuboctahedron.
inline constexpr uint8_t TRUNCATED_CUBOCTAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::TRUNCATED_CUBOCTAHEDRON);
/// Node id of the snub cube.
inline constexpr uint8_t SNUB_CUBE =
    static_cast<uint8_t>(Solids::BaseMesh::SNUB_CUBE);
/// Node id of the icosidodecahedron.
inline constexpr uint8_t ICOSIDODECAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::ICOSIDODECAHEDRON);
/// Node id of the truncated dodecahedron.
inline constexpr uint8_t TRUNCATED_DODECAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::TRUNCATED_DODECAHEDRON);
/// Node id of the truncated icosahedron.
inline constexpr uint8_t TRUNCATED_ICOSAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::TRUNCATED_ICOSAHEDRON);
/// Node id of the rhombicosidodecahedron.
inline constexpr uint8_t RHOMBICOSIDODECAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::RHOMBICOSIDODECAHEDRON);
/// Node id of the truncated icosidodecahedron.
inline constexpr uint8_t TRUNCATED_ICOSIDODECAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::TRUNCATED_ICOSIDODECAHEDRON);
/// Node id of the snub dodecahedron.
inline constexpr uint8_t SNUB_DODECAHEDRON =
    static_cast<uint8_t>(Solids::BaseMesh::SNUB_DODECAHEDRON);

/// Graph node count; node ids lie in [0, NUM_NODES).
inline constexpr int NUM_NODES =
    static_cast<int>(std::size(Solids::simple_registry));

/**
 * @brief Parameterized Conway operator a leg sweeps.
 * @details CHAMFER is a recipe-step leg kind; no graph edge uses it.
 */
enum class MorphOp : uint8_t {
  TRUNCATE, ///< Cuts off vertices to form faces.
  EXPAND,   ///< Separates faces and bridges the gaps.
  SNUB,     ///< Rotates separated faces and triangulates the gaps.
  CHAMFER   ///< Bevels edges to form faces.
};

/**
 * @brief Reseed primitive tabled on an edge.
 * @details ADOPT replaces the held family seed with the arrived solid at leg
 * completion (see adopts_seed).
 */
enum class Reseed : uint8_t {
  NONE, ///< Retains the held family seed.
  ADOPT ///< Uses the arrived solid as the held family seed.
};

/** Graph-edge sweep floor. */
inline constexpr float T_EPS = 0.02f;
/** Truncate clamp at the ambo (t = 0.5) end. */
inline constexpr float T_EPS_AMBO = 0.005f;
/** Snub clamp at the jitterbug bridge's octahedron end (t = 0.5), where the
 * collapsing edge measures 0.02 chord. */
inline constexpr float T_JITTERBUG_OCTA_MIN = 0.5104592f;

/** Truncate birth-floor fraction of the arrival param: a recipe-step truncate
 * leg is born at min(T_EPS, arrival * TRUNCATE_BIRTH_FRAC), so an arrival at or
 * below T_EPS still sweeps from a positive birth. */
inline constexpr float TRUNCATE_BIRTH_FRAC = 0.2f;
/**
 * @brief Birth param of a recipe-step truncate leg.
 * @param arrival Larger endpoint of the leg's sweep.
 * @return Birth param, at most T_EPS.
 */
constexpr float truncate_birth_floor(float arrival) {
  return std::min(T_EPS, arrival * TRUNCATE_BIRTH_FRAC);
}
/** Smallest truncate arrival a recipe-step leg sweeps to. */
inline constexpr float T_TRUNCATE_ARRIVAL_MIN = 0.002f;
/** Lower bound of the truncate ambo pinch; a near-side leg stops here. */
inline constexpr float T_TRUNCATE_PINCH_LOWER = 0.5f - T_EPS_AMBO;
/** Upper bound of the truncate ambo pinch: t = 0.5, where truncate returns
 * ambo. Recipe-morph coverage excludes (T_TRUNCATE_PINCH_LOWER,
 * T_TRUNCATE_PINCH_UPPER]. */
inline constexpr float T_TRUNCATE_PINCH_UPPER = 0.5f;
/** Upper truncate clamp for a far-side leg (arrival > 0.5): stops just below
 * t = 1, where the edge cut points coincide at each source vertex. A far-side
 * leg sweeps through the ambo pinch on the constant-topology truncate branch. */
inline constexpr float T_TRUNCATE_FAR_MAX = 1.0f - T_EPS_AMBO;
/** Nudge off the exact t = 0.5 truncate short-circuit, where truncate returns
 * ambo (E vertices, not 2E). */
inline constexpr float T_EPS_TRUNCATE_PINCH = 1e-4f;

/** @brief Returns @p t clear of the exact t = 0.5 truncate ambo short-circuit.
 * @details A far-side truncate sample landing on 0.5 is pushed to 0.5 +
 * T_EPS_TRUNCATE_PINCH so the leg stays on the constant-topology truncate
 * branch through the pinch instead of emitting one ambo frame.
 * @param t Truncate param.
 * @return @p t, or 0.5 + T_EPS_TRUNCATE_PINCH when @p t is exactly 0.5. */
inline constexpr float truncate_off_pinch(float t) {
  return t == 0.5f ? 0.5f + T_EPS_TRUNCATE_PINCH : t;
}

/** Operator-sweep frames per leg. */
inline constexpr int SWEEP_FRAMES = 24;
/** Settle (relax-slerp) frames appended to a settling leg; 0 for the rest. */
inline constexpr int SETTLE_FRAMES = 12;

/** Snub-dodecahedron cosmetic sweep twist. */
inline constexpr float SNUB_DODECAHEDRON_TWIST = 0.0f;
/** Live relax iteration cap at a settling edge's to_node end. */
inline constexpr int SETTLE_RELAX_ITERATIONS = 50;

/** Jitterbug icosa point: snub(tetrahedron, t, twist) at these values is the
 * exact regular icosahedron — all 30 edges equal with no relax (double-refined
 * t = 0.7299092432622736, twist = -0.3881395153701886). */
inline constexpr float T_JITTERBUG_ICOSA = 0.72990924f;
/// Snub twist paired with T_JITTERBUG_ICOSA.
inline constexpr float TWIST_JITTERBUG_ICOSA = -0.38813952f;
/** Jitterbug octa twist: snub(tetrahedron, 0.5, -pi/3) merges its 12 vertices
 * pairwise onto the octahedron's 6 (the jitterbug closure). */
inline constexpr float TWIST_JITTERBUG_OCTA = -math::PI_F / 3.0f;

/**
 * @brief One bidirectional graph edge: a single operator sweep on one seed.
 * @details Nodes and seed_solid are simple-registry indices. `settle` means
 * the to_node end uses the simple-registry canonical form.
 * `bridge` marks a symmetry-family crossing.
 */
struct EdgeSpec {
  uint8_t from_node;  /**< Node at the t_from end. */
  uint8_t to_node;    /**< Node at the t_to end. */
  uint8_t seed_solid; /**< Solid the op sweeps on (leg seed identity). */
  MorphOp op;         /**< Operator whose parameter the leg sweeps. */
  float t_from; /**< Parameter at from_node (untabled clamp applies at runtime).
                 */
  float t_to;   /**< Parameter at to_node. */
  float twist_from; /**< Snub twist at from_node (snub legs only). */
  float twist_to;   /**< Snub twist at to_node (snub legs only). */
  bool settle;      /**< to_node end uses the simple-registry canonical form. */
  Reseed reseed;    /**< Reseed primitive tabled for this row. */
  bool bridge;      /**< Crosses symmetry families. */
};

/** The 23 edges; every simple-registry solid is a node. */
inline constexpr EdgeSpec EDGES[] = {
    // Octahedral family (seed: cube, octahedron)
    {CUBE, TRUNCATED_CUBE, CUBE, MorphOp::TRUNCATE, 0.0f, Solids::T_TRUNC_CUBE,
     0.0f, 0.0f, false, Reseed::NONE, false},
    {CUBE, CUBOCTAHEDRON, CUBE, MorphOp::TRUNCATE, 0.0f, 0.5f, 0.0f, 0.0f,
     false, Reseed::NONE, false},
    {TRUNCATED_CUBE, CUBOCTAHEDRON, CUBE, MorphOp::TRUNCATE,
     Solids::T_TRUNC_CUBE, 0.5f, 0.0f, 0.0f, false, Reseed::NONE, false},
    {CUBE, RHOMBICUBOCTAHEDRON, CUBE, MorphOp::EXPAND, 0.0f,
     MeshOps::EXPAND_DEFAULT_T, 0.0f, 0.0f, false, Reseed::NONE, false},
    {CUBE, SNUB_CUBE, CUBE, MorphOp::SNUB, 0.0f, Solids::T_SNUB_CUBE, 0.0f,
     Solids::SNUB_CUBE_TWIST, true, Reseed::NONE, false},
    {CUBOCTAHEDRON, TRUNCATED_CUBOCTAHEDRON, CUBOCTAHEDRON, MorphOp::TRUNCATE,
     0.0f, Solids::T_TRUNC_CUBE, 0.0f, 0.0f, true, Reseed::NONE, false},
    {OCTAHEDRON, TRUNCATED_OCTAHEDRON, OCTAHEDRON, MorphOp::TRUNCATE, 0.0f,
     Solids::T_TRUNC_THIRD, 0.0f, 0.0f, false, Reseed::NONE, false},
    {TRUNCATED_OCTAHEDRON, CUBOCTAHEDRON, OCTAHEDRON, MorphOp::TRUNCATE,
     Solids::T_TRUNC_THIRD, 0.5f, 0.0f, 0.0f, false, Reseed::NONE, false},
    {OCTAHEDRON, CUBOCTAHEDRON, OCTAHEDRON, MorphOp::TRUNCATE, 0.0f, 0.5f, 0.0f,
     0.0f, false, Reseed::NONE, false},

    // Icosahedral family (seed: dodecahedron, icosahedron)
    {DODECAHEDRON, TRUNCATED_DODECAHEDRON, DODECAHEDRON, MorphOp::TRUNCATE,
     0.0f, Solids::T_TRUNC_ICOS, 0.0f, 0.0f, false, Reseed::NONE, false},
    {DODECAHEDRON, ICOSIDODECAHEDRON, DODECAHEDRON, MorphOp::TRUNCATE, 0.0f,
     0.5f, 0.0f, 0.0f, false, Reseed::NONE, false},
    {TRUNCATED_DODECAHEDRON, ICOSIDODECAHEDRON, DODECAHEDRON, MorphOp::TRUNCATE,
     Solids::T_TRUNC_ICOS, 0.5f, 0.0f, 0.0f, false, Reseed::NONE, false},
    {ICOSAHEDRON, TRUNCATED_ICOSAHEDRON, ICOSAHEDRON, MorphOp::TRUNCATE, 0.0f,
     Solids::T_TRUNC_THIRD, 0.0f, 0.0f, false, Reseed::NONE, false},
    {TRUNCATED_ICOSAHEDRON, ICOSIDODECAHEDRON, ICOSAHEDRON, MorphOp::TRUNCATE,
     Solids::T_TRUNC_THIRD, 0.5f, 0.0f, 0.0f, false, Reseed::NONE, false},
    {ICOSAHEDRON, ICOSIDODECAHEDRON, ICOSAHEDRON, MorphOp::TRUNCATE, 0.0f, 0.5f,
     0.0f, 0.0f, false, Reseed::NONE, false},
    {DODECAHEDRON, RHOMBICOSIDODECAHEDRON, DODECAHEDRON, MorphOp::EXPAND, 0.0f,
     MeshOps::EXPAND_DEFAULT_T, 0.0f, 0.0f, true, Reseed::NONE, false},
    {DODECAHEDRON, SNUB_DODECAHEDRON, DODECAHEDRON, MorphOp::SNUB, 0.0f,
     Solids::T_SNUB_DODECAHEDRON, 0.0f, SNUB_DODECAHEDRON_TWIST, true,
     Reseed::NONE, false},
    {ICOSIDODECAHEDRON, TRUNCATED_ICOSIDODECAHEDRON, ICOSIDODECAHEDRON,
     MorphOp::TRUNCATE, 0.0f, Solids::T_TRUNC_ICOS, 0.0f, 0.0f, true,
     Reseed::NONE, false},

    // Tetrahedral family and bridges
    {TETRAHEDRON, TRUNCATED_TETRAHEDRON, TETRAHEDRON, MorphOp::TRUNCATE, 0.0f,
     Solids::T_TRUNC_THIRD, 0.0f, 0.0f, false, Reseed::NONE, false},
    {TETRAHEDRON, OCTAHEDRON, TETRAHEDRON, MorphOp::TRUNCATE, 0.0f, 0.5f, 0.0f,
     0.0f, false, Reseed::ADOPT, true},
    {TRUNCATED_TETRAHEDRON, OCTAHEDRON, TETRAHEDRON, MorphOp::TRUNCATE,
     Solids::T_TRUNC_THIRD, 0.5f, 0.0f, 0.0f, false, Reseed::ADOPT, true},
    {TETRAHEDRON, ICOSAHEDRON, TETRAHEDRON, MorphOp::SNUB, 0.0f,
     T_JITTERBUG_ICOSA, 0.0f, TWIST_JITTERBUG_ICOSA, false, Reseed::ADOPT,
     true},
    // Jitterbug bridge: a snub sweep between two interior parameter points,
    // the exact regular icosahedron and the pairwise-merged octahedron.
    {ICOSAHEDRON, OCTAHEDRON, TETRAHEDRON, MorphOp::SNUB, T_JITTERBUG_ICOSA,
     0.5f, TWIST_JITTERBUG_ICOSA, TWIST_JITTERBUG_OCTA, false, Reseed::ADOPT,
     true},
};

/// Number of rows in EDGES.
inline constexpr int NUM_EDGES = static_cast<int>(std::size(EDGES));
static_assert(NUM_EDGES == 23);

/**
 * @brief Whether an edge is the icosahedron <-> octahedron jitterbug bridge:
 * a snub sweep whose t = 0.5 end collapses onto the octahedron by pairwise
 * vertex merge.
 * @param e Edge to test.
 * @return True for the jitterbug bridge.
 */
constexpr bool is_jitterbug_edge(const EdgeSpec &e) {
  return e.op == MorphOp::SNUB && e.to_node == OCTAHEDRON;
}

/**
 * @brief Clamps an edge endpoint inside its topology-constant interval.
 * @param edge Edge whose operator sets the interval.
 * @param t Endpoint param.
 * @return Clamped param.
 */
HS_FLASH_MEMBER constexpr float clamp_edge_endpoint(const EdgeSpec &edge,
                                                    float t) {
  t = std::max(t, T_EPS);
  if (edge.op == MorphOp::TRUNCATE)
    t = std::min(t, T_TRUNCATE_PINCH_LOWER);
  if (is_jitterbug_edge(edge))
    t = std::max(t, T_JITTERBUG_OCTA_MIN);
  return t;
}

/**
 * @brief Edges is_jitterbug_edge() accepts.
 * @return The number of SNUB rows landing on OCTAHEDRON.
 */
constexpr int jitterbug_edge_count() {
  int n = 0;
  for (int e = 0; e < NUM_EDGES; ++e)
    if (is_jitterbug_edge(EDGES[e]))
      ++n;
  return n;
}

static_assert(jitterbug_edge_count() == 1);

/**
 * @brief Whether the table is free of CHAMFER rows.
 * @return True when no edge sweeps MorphOp::CHAMFER.
 */
constexpr bool no_edge_sweeps_chamfer() {
  for (int e = 0; e < NUM_EDGES; ++e)
    if (EDGES[e].op == MorphOp::CHAMFER)
      return false;
  return true;
}

static_assert(no_edge_sweeps_chamfer());

static_assert(
    [] {
      for (const auto &edge : EDGES)
        if (edge.from_node == edge.to_node)
          return false;
      return true;
    }(),
    "Conway graph edges must join distinct nodes");

/** Largest node degree in the table (cuboctahedron, icosidodecahedron,
 * octahedron). */
inline constexpr int MAX_DEGREE = 5;

/**
 * @brief Whether an edge is incident to a node.
 * @param edge Index into EDGES.
 * @param node Simple-registry node id.
 * @return True iff the node is either endpoint.
 */
constexpr bool edge_touches(int edge, int node) {
  return EDGES[edge].from_node == node || EDGES[edge].to_node == node;
}

/**
 * @brief The opposite endpoint of an edge.
 * @param edge Index into EDGES; must be incident to @p node.
 * @param node Simple-registry node id at one endpoint.
 * @return The node id at the other endpoint.
 */
constexpr int edge_other_end(int edge, int node) {
  return EDGES[edge].from_node == node ? EDGES[edge].to_node
                                       : EDGES[edge].from_node;
}

/**
 * @brief Number of edges incident to a node.
 * @param node Simple-registry node id.
 * @return The node's degree in the graph.
 */
constexpr int node_degree(int node) {
  int n = 0;
  for (int e = 0; e < NUM_EDGES; ++e)
    if (edge_touches(e, node))
      ++n;
  return n;
}

/**
 * @brief Largest degree over every node in the table.
 * @return The maximum of node_degree() across all NUM_NODES nodes.
 */
constexpr int max_node_degree() {
  int m = 0;
  for (int node = 0; node < NUM_NODES; ++node) {
    const int d = node_degree(node);
    if (d > m)
      m = d;
  }
  return m;
}

// Bounds every edges_from() write against its MAX_DEGREE-sized destinations.
static_assert(max_node_degree() <= MAX_DEGREE,
              "an EDGES row pushed a node past MAX_DEGREE");

/**
 * @brief Collects the edges incident to a node, in table order.
 * @param node Simple-registry node id.
 * @param out Receives edge indices; must hold at least MAX_DEGREE entries.
 * @return Number of edges written.
 */
constexpr int edges_from(int node, uint8_t *out) {
  int n = 0;
  for (int e = 0; e < NUM_EDGES; ++e)
    if (edge_touches(e, node))
      out[n++] = static_cast<uint8_t>(e);
  return n;
}

// Degree pins: every node is covered; the five truncated forms sit between a
// seed and its ambo, the six out-and-back leaves are leaves.
static_assert(node_degree(TRUNCATED_TETRAHEDRON) == 2 &&
              node_degree(TRUNCATED_CUBE) == 2 &&
              node_degree(TRUNCATED_OCTAHEDRON) == 2 &&
              node_degree(TRUNCATED_DODECAHEDRON) == 2 &&
              node_degree(TRUNCATED_ICOSAHEDRON) == 2);
static_assert(node_degree(TETRAHEDRON) == 3);
static_assert(node_degree(CUBE) == 4 && node_degree(OCTAHEDRON) == 5);
static_assert(node_degree(DODECAHEDRON) == 4 && node_degree(ICOSAHEDRON) == 4);
static_assert(node_degree(CUBOCTAHEDRON) == 5 &&
              node_degree(ICOSIDODECAHEDRON) == 5);
static_assert(node_degree(RHOMBICUBOCTAHEDRON) == 1 &&
              node_degree(TRUNCATED_CUBOCTAHEDRON) == 1 &&
              node_degree(SNUB_CUBE) == 1 &&
              node_degree(RHOMBICOSIDODECAHEDRON) == 1 &&
              node_degree(TRUNCATED_ICOSIDODECAHEDRON) == 1 &&
              node_degree(SNUB_DODECAHEDRON) == 1);

/** Symmetry families a node belongs to. */
enum class Family : uint8_t {
  TETRAHEDRAL, ///< Tetrahedron rotation group.
  OCTAHEDRAL,  ///< Cube and octahedron rotation group.
  ICOSAHEDRAL  ///< Dodecahedron and icosahedron rotation group.
};

/**
 * @brief Symmetry family of a node.
 * @param node Simple-registry node id.
 * @return The rotation-group family the node's chain lives in.
 */
constexpr Family family(int node) {
  switch (node) {
  case TETRAHEDRON:
  case TRUNCATED_TETRAHEDRON:
    return Family::TETRAHEDRAL;
  case CUBE:
  case OCTAHEDRON:
  case CUBOCTAHEDRON:
  case TRUNCATED_CUBE:
  case TRUNCATED_OCTAHEDRON:
  case RHOMBICUBOCTAHEDRON:
  case TRUNCATED_CUBOCTAHEDRON:
  case SNUB_CUBE:
    return Family::OCTAHEDRAL;
  default:
    return Family::ICOSAHEDRAL;
  }
}

/**
 * @brief Whether every EDGES row's `bridge` flag matches a family change.
 * @return True when bridge rows, and only those, join different families.
 */
constexpr bool bridge_flags_consistent() {
  for (int e = 0; e < NUM_EDGES; ++e) {
    bool crosses = family(EDGES[e].from_node) != family(EDGES[e].to_node);
    if (crosses != EDGES[e].bridge)
      return false;
  }
  return true;
}
static_assert(bridge_flags_consistent());

// ---------------------------------------------------------------------------
// Walk policy
// ---------------------------------------------------------------------------

static_assert(NUM_NODES <= 32, "node sets are uint32_t bitmasks");

/** Hankin-swept nodes a destination pick excludes. */
inline constexpr int RECENT_SWEEPS = 4;
static_assert(RECENT_SWEEPS < NUM_NODES - 1,
              "the destination pick needs an eligible node");

/** Empty slot in a recent-sweep history. */
inline constexpr uint8_t NO_NODE = 0xFF;

/**
 * @brief Expands a node set by one edge hop.
 * @param set Node bitmask (bit n = node n).
 * @return @p set plus every node adjacent to a member.
 */
constexpr uint32_t expand_by_one_hop(uint32_t set) {
  uint32_t out = set;
  for (const auto &edge : EDGES) {
    if (set >> edge.from_node & 1u)
      out |= 1u << edge.to_node;
    if (set >> edge.to_node & 1u)
      out |= 1u << edge.from_node;
  }
  return out;
}

/**
 * @brief Shortest-path leg count between two nodes.
 * @param from Start node id.
 * @param to Goal node id.
 * @return Edge hops on a shortest path, or -1 when @p to is unreachable.
 */
HS_FLASH_MEMBER constexpr int hops(int from, int to) {
  uint32_t reached = 1u << from;
  int d = 0;
  while (!(reached >> to & 1u)) {
    const uint32_t next = expand_by_one_hop(reached);
    if (next == reached)
      return -1;
    reached = next;
    ++d;
  }
  return d;
}

/**
 * @brief Whether every node reaches every other node.
 * @return True when the graph is connected.
 */
constexpr bool graph_connected() {
  for (int node = 0; node < NUM_NODES; ++node)
    if (hops(TETRAHEDRON, node) < 0)
      return false;
  return true;
}
static_assert(graph_connected());

/**
 * @brief Pushes a Hankin-swept node onto a recent-sweep history.
 * @param recent RECENT_SWEEPS node ids, most recent first; NO_NODE marks an
 * empty slot.
 * @param node Node just swept.
 */
constexpr void record_sweep(uint8_t *recent, int node) {
  for (int i = RECENT_SWEEPS - 1; i > 0; --i)
    recent[i] = recent[i - 1];
  recent[0] = static_cast<uint8_t>(node);
}

/**
 * @brief Whether a node is in a recent-sweep history.
 * @param recent RECENT_SWEEPS node ids (see record_sweep).
 * @param node Node id.
 * @return True when @p node was among the last RECENT_SWEEPS sweeps.
 */
constexpr bool recently_swept(const uint8_t *recent, int node) {
  for (int i = 0; i < RECENT_SWEEPS; ++i)
    if (recent[i] == node)
      return true;
  return false;
}

/**
 * @brief Uniform random destination: any node other than @p node and the
 * recently swept ones.
 * @details The rule ignores graph position, so long-run sweep counts are
 * uniform over the nodes.
 * @param node Current node id.
 * @param recent RECENT_SWEEPS node ids (see record_sweep).
 * @param rnd Uniform random 32-bit value (e.g. hs::random()()).
 * @return Destination node id.
 */
HS_FLASH_MEMBER constexpr int pick_destination(int node, const uint8_t *recent,
                                               uint32_t rnd) {
  int eligible = 0;
  for (int n = 0; n < NUM_NODES; ++n)
    if (n != node && !recently_swept(recent, n))
      ++eligible;
  HS_CHECK(eligible > 0, "pick_destination: every node is excluded");
  int pick = static_cast<int>(rnd % static_cast<uint32_t>(eligible));
  for (int n = 0; n < NUM_NODES; ++n)
    if (n != node && !recently_swept(recent, n) && pick-- == 0)
      return n;
  __builtin_unreachable();
}

/**
 * @brief Next leg on a shortest path to @p dest; ties between equally short
 * paths are broken uniformly by @p rnd.
 * @param node Current node id.
 * @param dest Destination node id; must differ from @p node.
 * @param rnd Uniform random 32-bit value (e.g. hs::random()()).
 * @return Index into EDGES of the next leg.
 */
HS_FLASH_MEMBER constexpr int next_edge_toward(int node, int dest,
                                               uint32_t rnd) {
  HS_CHECK(node >= 0 && node < NUM_NODES && dest >= 0 && dest < NUM_NODES &&
               node != dest,
           "next_edge_toward: node/dest out of range or equal");
  const int d = hops(node, dest);
  int closer = 0;
  for (int e = 0; e < NUM_EDGES; ++e)
    if (edge_touches(e, node) && hops(edge_other_end(e, node), dest) == d - 1)
      ++closer;
  int pick = static_cast<int>(rnd % static_cast<uint32_t>(closer));
  for (int e = 0; e < NUM_EDGES; ++e)
    if (edge_touches(e, node) && hops(edge_other_end(e, node), dest) == d - 1 &&
        pick-- == 0)
      return e;
  __builtin_unreachable();
}

/** Deterministic profile tour: a fixed edge cycle from the tetrahedron that
 * visits all 18 nodes, traverses every settle edge and every family bridge,
 * and returns to the tetrahedron with the registry seed state, so the cycle
 * wraps seamlessly. */
inline constexpr uint8_t ORDERED_TOUR[] = {
    18, 20, 6,  7,  5,  5,  1,  3,  3,  4,  4, 0,  2,  8,  19,
    21, 12, 13, 17, 17, 10, 15, 15, 16, 16, 9, 11, 14, 22, 19};
/// Number of edges in ORDERED_TOUR.
inline constexpr int ORDERED_TOUR_LEN =
    static_cast<int>(std::size(ORDERED_TOUR));

/**
 * @brief Whether ORDERED_TOUR is a closed walk from TETRAHEDRON covering
 * every node.
 * @return True when the tour is valid.
 */
constexpr bool ordered_tour_valid() {
  bool seen[NUM_NODES] = {};
  int node = TETRAHEDRON;
  seen[node] = true;
  for (int i = 0; i < ORDERED_TOUR_LEN; ++i) {
    const int e = ORDERED_TOUR[i];
    if (e >= NUM_EDGES || !edge_touches(e, node))
      return false;
    node = edge_other_end(e, node);
    seen[node] = true;
  }
  if (node != TETRAHEDRON)
    return false;
  for (int i = 0; i < NUM_NODES; ++i)
    if (!seen[i])
      return false;
  return true;
}
static_assert(ordered_tour_valid());

/**
 * @brief Whether ORDERED_TOUR traverses every settle edge and every family
 * bridge.
 * @return True when every heavy leg is covered.
 */
constexpr bool ordered_tour_covers_heavy_legs() {
  bool has[NUM_EDGES] = {};
  for (int i = 0; i < ORDERED_TOUR_LEN; ++i)
    has[ORDERED_TOUR[i]] = true;
  for (int e = 0; e < NUM_EDGES; ++e)
    if ((EDGES[e].settle || EDGES[e].bridge) && !has[e])
      return false;
  return true;
}
static_assert(ordered_tour_covers_heavy_legs());

/**
 * @brief Deterministic edge choice for HS_PROFILE_ORDERED_CYCLE builds: one
 * pass of ORDERED_TOUR, then the cycle repeats.
 * @param leg_index Monotonic leg counter.
 * @return Index into EDGES of the tour's next leg.
 */
constexpr int pick_next_edge_ordered(uint32_t leg_index) {
  return ORDERED_TOUR[leg_index % static_cast<uint32_t>(ORDERED_TOUR_LEN)];
}

// ---------------------------------------------------------------------------
// Seed reconciliation
// ---------------------------------------------------------------------------

/**
 * @brief Whether a solid is one of the five Platonic seeds.
 * @param solid Simple-registry index.
 * @return True for tetra/cube/octa/dodeca/icosa.
 */
constexpr bool is_platonic(int solid) {
  return solid >= 0 && solid <= ICOSAHEDRON;
}

/**
 * @brief Platonic dual partner (tetrahedron is self-dual).
 * @param solid Platonic simple-registry index.
 * @return The dual's registry index, or -1 for a non-Platonic input.
 */
constexpr int dual_platonic(int solid) {
  switch (solid) {
  case TETRAHEDRON:
    return TETRAHEDRON;
  case CUBE:
    return OCTAHEDRON;
  case OCTAHEDRON:
    return CUBE;
  case DODECAHEDRON:
    return ICOSAHEDRON;
  case ICOSAHEDRON:
    return DODECAHEDRON;
  default:
    return -1;
  }
}

/**
 * @brief Action required on the held seed before a leg may start.
 * @details The persistent seed mesh is always one of the five Platonic solids;
 * DERIVE_AMBO legs build their working seed as ambo(held seed) without
 * replacing it.
 */
enum class SeedFix : uint8_t {
  KEEP,        /**< Held seed already matches the edge's seed_solid. */
  DUAL_SWAP,   /**< seed := dual(seed) at the ambo crossover (t = 0.5). */
  DERIVE_AMBO, /**< Leg seed := ambo(held seed); held seed unchanged. */
  REGEN_TETRA, /**< seed := registry tetrahedron (tetrahedron-seeded leg
               * departing a held octahedron or icosahedron). */
  INVALID,     /**< No legal reconciliation; the caller must trap. */
};

/**
 * @brief Resolves the seed reconciliation for departing on an edge.
 * @param edge Index into EDGES of the leg about to start.
 * @param held_identity Registry index of the solid the persistent seed mesh
 * represents (always Platonic).
 * @return The required SeedFix; INVALID when the walk state is corrupt.
 */
constexpr SeedFix seed_fix_at_start(int edge, int held_identity) {
  const EdgeSpec &e = EDGES[edge];
  if (e.seed_solid == held_identity)
    return SeedFix::KEEP;
  if (!is_platonic(e.seed_solid)) {
    if (e.seed_solid == CUBOCTAHEDRON &&
        (held_identity == CUBE || held_identity == OCTAHEDRON))
      return SeedFix::DERIVE_AMBO;
    if (e.seed_solid == ICOSIDODECAHEDRON &&
        (held_identity == DODECAHEDRON || held_identity == ICOSAHEDRON))
      return SeedFix::DERIVE_AMBO;
    return SeedFix::INVALID;
  }
  if (e.seed_solid == dual_platonic(held_identity))
    return SeedFix::DUAL_SWAP;
  if (e.seed_solid == TETRAHEDRON &&
      (held_identity == OCTAHEDRON || held_identity == ICOSAHEDRON))
    return SeedFix::REGEN_TETRA;
  return SeedFix::INVALID;
}

/**
 * @brief Whether a completed graph leg adopts its arrival as the seed.
 * @param edge Completed leg.
 * @param arrived Registry index of the node the leg arrived at.
 * @param arrived_at_to True when the leg arrived at `EdgeSpec::to_node`.
 * @return True when the arrival becomes the held seed.
 */
constexpr bool adopts_seed(const EdgeSpec &edge, int arrived,
                           bool arrived_at_to) {
  return edge.reseed == Reseed::ADOPT && is_platonic(arrived) &&
         (arrived_at_to || arrived == ICOSAHEDRON);
}

/**
 * @brief Resolves a departing leg's held identity; INVALID marks corrupt state.
 * @param edge Index into EDGES of the leg about to start.
 * @param node Registry index of the node the leg departs from.
 * @param held Registry index of the currently held seed solid.
 * @param fix Receives the SeedFix to apply.
 * @return Held seed identity after the fix.
 */
constexpr int reconciled_seed_identity(int edge, int node, int held,
                                       SeedFix &fix) {
  fix = seed_fix_at_start(edge, held);
  if (fix == SeedFix::DUAL_SWAP) {
    if (node != CUBOCTAHEDRON && node != ICOSIDODECAHEDRON)
      fix = SeedFix::INVALID;
    else
      held = dual_platonic(held);
  } else if (fix == SeedFix::REGEN_TETRA) {
    if (node != OCTAHEDRON && node != ICOSAHEDRON)
      fix = SeedFix::INVALID;
    else
      held = TETRAHEDRON;
  }
  if (fix != SeedFix::DERIVE_AMBO && held != EDGES[edge].seed_solid)
    fix = SeedFix::INVALID;
  return held;
}

} // namespace ConwayGraph
