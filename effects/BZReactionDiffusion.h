/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * LICENSE: ALL RIGHTS RESERVED. No redistribution or use without explicit
 * permission.
 */
#pragma once

/**
 * @file BZReactionDiffusion.h
 * @brief Belousov-Zhabotinsky reaction-diffusion on a Fibonacci lattice
 *        sphere.
 */

#include "core/platform/effect_identity.h"
#include <algorithm>
#include <cstring>
#include "effects/common/palette_recipes.h"
#include "core/engine/engine.h"
#include "core/render/spacetime.h"
#include "effects/common/reaction_diffusion.h"

namespace hs_test {
namespace effects_tests {
struct BZWhiteBox;
} // namespace effects_tests
} // namespace hs_test

/**
 * @brief Belousov-Zhabotinsky reaction-diffusion on a Fibonacci lattice sphere.
 *
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 *
 * @details
 * Three species (A, B, C) evolve via cyclic Lotka-Volterra competition
 * (A→B→C→A), sustaining spiral waves. State is Q16 so the small diffusion
 * steps at the low end of the Diff slider are not rounded away.
 */
template <int W, int H>
class BZReactionDiffusion
    : public ReactionDiffusionBase<BZReactionDiffusion<W, H>, W, H> {
  using Base = ReactionDiffusionBase<BZReactionDiffusion<W, H>, W, H>;
  friend Base;

  // Bring dependent-base names into scope (template base requires this).
  using Base::for_each_neighbor;
  using Base::from_q16;
  using Base::init_lattice;
  using Base::orient_lattice;
  using Base::prepare_lattice_basis;
  using Base::Q16_SCALE;
  using Base::RD_K;
  using Base::RD_N;
  using Base::refine_render_center;
  using Base::rasterize_lattice;
  using Base::to_q16;
  using typename Base::LatticeBasis;
  using typename Base::FloatRgb;

  /// Copies the lattice positions into the persistent arena.
  static constexpr bool FLASH_NODES = false;

public:
  /// Machine/display identity and compatibility keys.
  static constexpr hs::EffectIdentity EFFECT_IDENTITY =
      hs::effect_identities::BZReactionDiffusion::VALUE;
  /// Canonical machine ID.
  static constexpr std::string_view EFFECT_ID = EFFECT_IDENTITY.machine_id;

  /**
   * @brief Default-constructs the effect; all setup is deferred to init().
   */
  BZReactionDiffusion() = default;

  /**
   * @brief Carves the arenas, registers tunable params, builds the lattice,
   *        and seeds the initial spiral nuclei.
   */
  void init() override {
    constexpr size_t PERSISTENT_BYTES = 184 * 1024;
    // With temporal sampling the lattice basis outlives every substep's
    // mirrors; without it the oriented lattice follows the popped mirrors.
    constexpr size_t PHYSICS_SCRATCH_BYTES =
        sizeof(LatticeBasis) + 3u * RD_N * sizeof(float);
    constexpr size_t RASTER_SCRATCH_BYTES = RD_N * sizeof(math::Vector);
    constexpr size_t SCRATCH_BYTES =
        PHYSICS_SCRATCH_BYTES > RASTER_SCRATCH_BYTES ? PHYSICS_SCRATCH_BYTES
                                                     : RASTER_SCRATCH_BYTES;
    // Peak-phase blocks: the lattice basis and the generation mirrors.
    constexpr size_t SCRATCH_TENANTS = 4;
    Base::template configure_rd_arenas<uint16_t, 3, PERSISTENT_BYTES, 0,
                                       SCRATCH_BYTES, SCRATCH_TENANTS>();

    this->template register_described_params<
        &BZReactionDiffusion::parameter_fields>(params);

    allocate_state();
    init_lattice();
    seed_spiral_nuclei();

    const GenerativePalette palette{
        EffectPaletteRecipes::bz_reaction_diffusion()};
    color_a = FloatRgb(palette.get(0.0f).color);
    color_b = FloatRgb(palette.get(0.5f).color);
    color_c = FloatRgb(palette.get(1.0f).color);
  }

private:
  static constexpr float DIFF_MAX = 0.1f;
  static constexpr float SPEED_MAX = 1.0f;
  static_assert(SPEED_MAX * DIFF_MAX * 2 * RD_K <= 2.0f,
                "diffusion exceeds the explicit Euler stability bound");

  friend struct ::hs_test::effects_tests::BZWhiteBox;

  /**
   * @brief Concentration-sum floor below which a location is treated as empty.
   * @details Guards the blended concentration; KERNEL_MIN_TOTAL_WEIGHT guards
   * the kernel weight sum.
   */
  static constexpr float SPECIES_EMPTY_EPS = 1e-6f;

  // Simulation tuning.
  static constexpr int CLUSTERS_PER_SPECIES =
      3;                                      // seed blobs per species at init
  static constexpr int STEPS_PER_FRAME = 2;   // physics substeps per render
  static constexpr int NUM_PERTURBATIONS = 8; // random nudges per physics step
  static constexpr int PERTURB_AMOUNT = 771;  // Q16 nudge

  // ---------------------------------------------------------------------------
  // Initialization helpers
  // ---------------------------------------------------------------------------

  /**
   * @brief Allocates the three persistent Q16 species arrays and zeroes them.
   */
  void allocate_state() {
    constexpr size_t BYTES = RD_N * sizeof(uint16_t);
    state.A = persistent_arena.allocate_n<uint16_t>(RD_N);
    state.B = persistent_arena.allocate_n<uint16_t>(RD_N);
    state.C = persistent_arena.allocate_n<uint16_t>(RD_N);
    memset(state.A, 0, BYTES);
    memset(state.B, 0, BYTES);
    memset(state.C, 0, BYTES);
  }

  // ---------------------------------------------------------------------------
  // Seeding
  // ---------------------------------------------------------------------------

  /**
   * @brief Saturates `clusters` blobs — a random node plus its neighbors — in
   *        one Q16 species field.
   * @param field Per-node Q16 samples of one species, RD_N entries.
   * @param clusters Blob count.
   * @note Draws exactly one hs::rand_int(0, RD_N) per cluster from the global
   *       deterministic RNG, so the blob count and the order fields are seeded
   *       in are both part of the global-determinism contract.
   */
  HS_FLASH_MEMBER static void seed_blobs(uint16_t *field, int clusters) {
    for (int i = 0; i < clusters; ++i) {
      int center = hs::rand_int(0, RD_N);
      field[center] = 65535;
      for_each_neighbor(center, [&](int nb) { field[nb] = 65535; });
    }
  }

  /**
   * @brief Seeds CLUSTERS_PER_SPECIES saturated blobs per species.
   * @details Seeds A, then B, then C; the order fixes the RNG stream
   *          position for everything downstream.
   */
  HS_FLASH_MEMBER void seed_spiral_nuclei() {
    uint16_t *species[] = {state.A, state.B, state.C};
    for (uint16_t *field : species)
      seed_blobs(field, CLUSTERS_PER_SPECIES);
  }

  // ---------------------------------------------------------------------------
  // Physics: Lotka-Volterra reaction + graph Laplacian diffusion
  // ---------------------------------------------------------------------------

  /**
   * @brief Advances one species by a single diffusion + competition step.
   * @param conc Current concentration of this species in [0.0, 1.0].
   * @param predator Concentration of the species that preys on this one,
   *                 in [0.0, 1.0].
   * @param laplacian Graph-Laplacian of this species over its neighbors.
   * @return Updated concentration as a Q16 sample in [0, 65535].
   * @details Combines Fickian diffusion (D * laplacian) with Lotka-Volterra
   *          competition (conc * (1 - conc - alpha * predator)), scaled by the
   *          timestep dt.
   */
  HS_O3_FN uint16_t advance_species(float conc, float predator,
                                    float laplacian) const {
    return to_q16(conc + (params.diffusion * laplacian +
                          conc * (1 - conc - params.alpha * predator)) *
                             params.dt);
  }

  /**
   * @brief Applies stochastic perturbations to prevent convergence.
   * @param n_a Species A buffer to nudge (Q16, modified in place).
   * @param n_b Species B buffer to nudge (Q16, modified in place).
   * @param n_c Species C buffer to nudge (Q16, modified in place).
   * @details Nudges NUM_PERTURBATIONS random nodes by PERTURB_AMOUNT (Q16)
   *          scaled by the timestep, saturating at 65535; at dt = 0 the nudge
   *          is 0.
   * @note Makes 2*NUM_PERTURBATIONS global RNG draws per call whatever the
   *       timestep.
   */
  void perturb_state(uint16_t *n_a, uint16_t *n_b, uint16_t *n_c) {
    const int amount = static_cast<int>(PERTURB_AMOUNT * params.dt);
    for (int p = 0; p < NUM_PERTURBATIONS; p++) {
      int idx = hs::rand_int(0, RD_N);
      int s = hs::rand_int(0, 3);
      uint16_t *t = (s == 0) ? n_a : (s == 1) ? n_b : n_c;
      t[idx] = static_cast<uint16_t>(
          std::min(static_cast<int>(t[idx]) + amount, 65535));
    }
  }

  /**
   * @brief Runs one full physics step: reaction-diffusion plus perturbation.
   * @param s_a Species A state (Q16, advanced in place).
   * @param s_b Species B state (Q16, advanced in place).
   * @param s_c Species C state (Q16, advanced in place).
   * @param f_a Float mirror (RD_N) of the current A generation.
   * @param f_b Float mirror (RD_N) of the current B generation.
   * @param f_c Float mirror (RD_N) of the current C generation.
   * @details Jacobi: the update reads only the float mirror of the current
   *          generation, so writing the state in place never feeds a
   *          half-updated neighbor into the Laplacian.
   */
  HS_O3_FN void step_physics(uint16_t *s_a, uint16_t *s_b, uint16_t *s_c,
                             float *f_a, float *f_b, float *f_c) {
    for (int i = 0; i < RD_N; i++) {
      f_a[i] = from_q16(s_a[i]);
      f_b[i] = from_q16(s_b[i]);
      f_c[i] = from_q16(s_c[i]);
    }
    for (int i = 0; i < RD_N; i++) {
      float a = f_a[i];
      float b = f_b[i];
      float c = f_c[i];

      float sum_a = 0, sum_b = 0, sum_c = 0;
      for_each_neighbor(i, [&](int ni) {
        sum_a += f_a[ni];
        sum_b += f_b[ni];
        sum_c += f_c[ni];
      });
      float l_a = sum_a - RD_K * a;
      float l_b = sum_b - RD_K * b;
      float l_c = sum_c - RD_K * c;

      s_a[i] = advance_species(a, c, l_a);
      s_b[i] = advance_species(b, a, l_b);
      s_c[i] = advance_species(c, b, l_c);
    }

    perturb_state(s_a, s_b, s_c);
  }

  // ---------------------------------------------------------------------------
  // Rendering: compact biweight kernel interpolation
  // ---------------------------------------------------------------------------

  /**
   * @brief Gathers a render stencil: the center node and its one-ring.
   * @tparam OnSlot Callable accepting (slot, node_index).
   * @param nodes Node positions in the query's frame, indexed by node id.
   * @param center Center node id, already refined.
   * @param positions Receives the RD_K + 1 stencil positions.
   * @param on_slot Callable invoked as `on_slot(slot, node_index)` once per
   * stencil slot, filling whatever per-node payload the caller interpolates.
   * @note always_inline rather than HS_O3_FN: the mismatched optimize
   * attribute would keep GCC from inlining this into the -O3 shader body.
   */
  template <typename OnSlot>
  static HS_HOT_INLINE void gather_stencil(const math::Vector *nodes,
                                           int center, math::Vector *positions,
                                           OnSlot &&on_slot) {
    positions[0] = nodes[center];
    on_slot(0, center);
    int k = 1;
    for_each_neighbor(center, [&](int ni) {
      positions[k] = nodes[ni];
      on_slot(k, ni);
      ++k;
    });
  }

  /**
   * @brief Runs the compact biweight kernel over a gathered stencil.
   * @tparam OnWeight Callable accepting (slot, weight).
   * @param rv Sub-sample direction (unit vector on the sphere).
   * @param positions Stencil positions from gather_stencil.
   * @param on_weight Callable invoked as `on_weight(slot, weight)` for every
   * stencil slot inside the support radius.
   */
  template <typename OnWeight>
  static HS_HOT_INLINE void accumulate_stencil(const math::Vector &rv,
                                               const math::Vector *positions,
                                               OnWeight &&on_weight) {
    for (int j = 0; j < RD_K + 1; ++j)
      Base::with_biweight_weight(math::distance_squared(positions[j], rv),
                                 [&](float w)
                                     HS_HOT_INLINE { on_weight(j, w); });
  }

  /**
   * @brief Hoisted SSAA body for one pixel: refine once, re-weight per sample.
   * @tparam SAMPLES Sub-samples per pixel.
   * @tparam SampleFn Callable (int) -> Vector giving sub-sample directions.
   * @param seed Cubemap-LUT seed node id for this pixel.
   * @param center_rv Direction at the pixel center, in the frame of
   *        @p lattice.
   * @param lattice Node positions in the frame of @p center_rv.
   * @param sample Sub-sample directions, in the same frame.
   * @param ca Palette color for species A.
   * @param cb Palette color for species B.
   * @param cc Palette color for species C.
   * @return The finished, alpha-premultiplied pixel.
   * @details Sub-samples re-weight one stencil gathered at the pixel center,
   * which can reach past one node spacing at low vertical resolution.
   */
  template <int SAMPLES, typename SampleFn>
  HS_HOT_INLINE Pixel shade_stencil(int seed, const math::Vector &center_rv,
                                    const math::Vector *lattice,
                                    SampleFn &&sample, const FloatRgb &ca,
                                    const FloatRgb &cb,
                                    const FloatRgb &cc) const {
    int center = refine_render_center(center_rv, lattice, seed);
    math::Vector spos[RD_K + 1];
    uint16_t sa[RD_K + 1], sb[RD_K + 1], sc[RD_K + 1];
    gather_stencil(lattice, center, spos, [&](int slot, int ni) {
      sa[slot] = state.A[ni];
      sb[slot] = state.B[ni];
      sc[slot] = state.C[ni];
    });

    constexpr float INV_SAMPLES = 1.0f / SAMPLES;
    float mix_a = 0, mix_b = 0, mix_c = 0;
    for (int i = 0; i < SAMPLES; ++i) {
      math::Vector v = sample(i);
      float tw = 0, wa = 0, wb = 0, wc = 0;
      accumulate_stencil(v, spos, [&](int j, float w) {
        wa += sa[j] * w;
        wb += sb[j] * w;
        wc += sc[j] * w;
        tw += w;
      });
      float species_sum = wa + wb + wc;
      if (tw <= Base::KERNEL_MIN_TOTAL_WEIGHT ||
          species_sum < SPECIES_EMPTY_EPS * Q16_SCALE * tw)
        continue;
      // Normalize species mass, floored by the weighted Q16 unit concentration.
      const float sample_normalizer = fmaxf(species_sum, Q16_SCALE * tw);
      float scale = INV_SAMPLES / sample_normalizer;
      mix_a += wa * scale;
      mix_b += wb * scale;
      mix_c += wc * scale;
    }
    float accum_r = ca.r * mix_a + cb.r * mix_b + cc.r * mix_c;
    float accum_g = ca.g * mix_a + cb.g * mix_b + cc.g * mix_c;
    float accum_b = ca.b * mix_a + cb.b * mix_b + cc.b * mix_c;
    return Pixel(round_linear_channel(accum_r), round_linear_channel(accum_g),
                 round_linear_channel(accum_b));
  }

  /**
   * @brief Shades one pixel against the oriented lattice.
   * @tparam Grid Scan::Shader::SsaaGrid type supplying the sub-pixel offsets.
   * @param seed Cubemap-LUT seed node id for this pixel (from the vertex shader).
   * @param center_rv World-space direction at the pixel center.
   * @param world_nodes Oriented lattice node positions.
   * @param grid Row's SSAA sub-pixel grid.
   * @param x Pixel column.
   * @param ca Palette color for species A.
   * @param cb Palette color for species B.
   * @param cc Palette color for species C.
   * @return The finished, alpha-premultiplied pixel.
   */
  template <typename Grid>
  HS_O3_FN Pixel shade_pixel(int seed, const math::Vector &center_rv,
                             const math::Vector *world_nodes, const Grid &grid,
                             int x, const FloatRgb &ca, const FloatRgb &cb,
                             const FloatRgb &cc) const {
    return shade_stencil<Grid::SAMPLES>(
        seed, center_rv, world_nodes,
        [&](int i) HS_HOT_INLINE { return grid.at(x, i); }, ca, cb, cc);
  }

  /**
   * @brief Advances the species in place.
   * @param substeps Physics substeps to run.
   */
  void advance(int substeps) {
    ScratchScope physics_guard(scratch_arena_a);
    HS_PROFILE(bz_physics);
    float *f_a = scratch_arena_a.allocate_n<float>(RD_N);
    float *f_b = scratch_arena_a.allocate_n<float>(RD_N);
    float *f_c = scratch_arena_a.allocate_n<float>(RD_N);
    for (int k = 0; k < substeps; ++k)
      step_physics(state.A, state.B, state.C, f_a, f_b, f_c);
  }

  /**
   * @brief Rasterizes the current species with SSAA against the lattice
   *        oriented at the current endpoint.
   * @param canvas Destination canvas; an open TimeWindowScope limits the columns.
   */
  void shade(Canvas &canvas) {
    auto lattice = [this] {
      HS_PROFILE(bz_orient);
      return orient_lattice();
    }();
    math::Vector *world_nodes = lattice.get();

    const FloatRgb &ca = color_a;
    const FloatRgb &cb = color_b;
    const FloatRgb &cc = color_c;

    auto pixel_shader = [&](Fragment &frag, const auto &grid, int x) -> Pixel {
      return shade_pixel(static_cast<int>(frag.v0), frag.pos, world_nodes, grid,
                         x, ca, cb, cc);
    };

    HS_PROFILE(bz_raster);
    rasterize_lattice(canvas, pixel_shader);
  }

  /**
   * @brief Rasterizes the current species with SSAA, each column against the
   *        lattice at its sweep time.
   * @param canvas Destination canvas; an open TimeWindowScope limits the columns.
   * @param basis The frame's per-column lattice frames.
   */
  HS_HOT_FLASH_MEMBER void shade_columns(Canvas &canvas,
                                         const LatticeBasis &basis) const {
    HS_PROFILE(bz_raster);
    Scan::Shader::walk_object_grid<W, H>(
        canvas, basis,
        [&](const math::Vector &center, const Scan::ObjectColumn &column,
            const auto &grid, int) HS_HOT_INLINE {
          using Grid = std::remove_cvref_t<decltype(grid)>;
          return shade_stencil<Grid::SAMPLES>(
              Base::cube_lut.lookup(center), center, Base::nodes,
              [&](int i) HS_HOT_INLINE { return grid.at(column, i); }, color_a,
              color_b, color_c);
        });
  }

  /**
   * @brief Advances the simulation and rasterizes it in sweep slabs.
   * @param canvas Destination canvas to draw into.
   * @details With temporal sampling enabled, each substep is followed by the
   * slab of columns that ends its share of the frame, shaded through the
   * frame's per-column lattice frames. Disabled, every substep runs and the
   * oriented lattice is shaded once.
   */
  void render(Canvas &canvas) {
    ScratchScope frame_guard(scratch_arena_a);
    HS_PROFILE(bz_render);
    if (!Spacetime::flat_surface()) {
      const LatticeBasis &basis = *prepare_lattice_basis();
      Spacetime::simulate_in_slabs<STEPS_PER_FRAME, STEPS_PER_FRAME>(
          canvas, [this](int substeps) { advance(substeps); },
          [&] { shade_columns(canvas, basis); });
    } else {
      advance(STEPS_PER_FRAME);
      shade(canvas);
    }
  }

  // ---------------------------------------------------------------------------
  // Member data
  // ---------------------------------------------------------------------------

  /**
   * @brief Persistent Q16 concentration buffers for the three species.
   * @details A, B, and C each point to RD_N samples in [0, 65535].
   */
  struct {
    uint16_t *A = nullptr, *B = nullptr, *C = nullptr;
  } state;

  /** @brief Per-species palette channels converted once in init(). */
  FloatRgb color_a{}, color_b{}, color_c{};

  /** @brief User-tunable Lotka-Volterra and diffusion parameters. */
  struct Params {
    float alpha = 3.0f;      /**< Competition (predation) coefficient. */
    float diffusion = 0.05f; /**< Diffusion coefficient. */
    float dt = 0.35f;        /**< Integration timestep per substep. */
  } params;

  /** @brief GUI parameter descriptions, in registration order.
   *  @return Tuple of `Control::Field` descriptors, one per parameter. */
  static constexpr auto parameter_fields() {
    return std::tuple{
        // Predation coefficient; bounded only by to_q16's [0,1] clamp, so a
        // high value saturates.
        Control::Field<Params, float>{.id = "alpha",
                                      .member = &Params::alpha,
                                      .name = "Compete",
                                      .spec = {.min = 0.0f, .max = 4.0f}},
        Control::Field<Params, float>{.id = "diffusion",
                                      .member = &Params::diffusion,
                                      .name = "Diff",
                                      .spec = {.min = 0.001f, .max = DIFF_MAX}},
        Control::Field<Params, float>{.id = "dt",
                                      .member = &Params::dt,
                                      .name = "Speed",
                                      .spec = {.min = 0.0f, .max = SPEED_MAX}}};
  }
};
