/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <type_traits>
#include "core/render/sdf.h"
#include "core/render/shading.h"
#include "core/render/sdf/face_classes.h"
#include "core/mesh/mesh_state.h"
#include "core/color/color.h"
#include "core/render/filter/pipeline.h"
#include "core/render/canvas.h"
#include "core/platform/platform.h"
#include "core/render/scan/raster.h"
#include "core/render/scan/face_raster.h"
#include "core/render/scan/swept_face.h"
#include "core/render/scan/mesh_capture.h"

/**
 * @file mesh.h
 * @brief Mesh instance scan dispatch.
 */

namespace Scan {

HS_O3_BEGIN
/**
 * @brief Rasterizes a polygonal mesh by drawing each face as an SDF::PreparedFace.
 * @details Without a face-shader setup callback the face index reaches the
 * shader in register v2; with one, it reaches the shader only through what
 * the callback hoists.
 * canvas.debug() does not tint a mesh. Under the canvas's column-time basis
 * each face's bounds are swept by its arc and every pixel is evaluated along
 * its column's rotated direction. An open TimeWindowScope limits the scan to its
 * columns; in a deformation scan, Scan::ColumnBasis::mesh.selected_faces
 * selects the faces each pass draws.
 */
struct Mesh {
private:
  /** @brief Binds a face index to the shader's v2 input. */
  template <typename Shader>
  HS_HOT_INLINE static auto face_index_shader(size_t index, Shader &shader) {
    return [index, &shader](const math::Vector &p, Fragment &f) {
      f.v2 = static_cast<float>(index);
      shader(p, f);
    };
  }

  /** @brief Source-space face probe with a screen-space AA reach.
   * @tparam W Canvas width in pixels.
   * @tparam Pixels Current per-pixel map. */
  template <int W, typename Pixels> struct MappedFace {
    static constexpr bool is_solid = true; ///< Filled face.
    const SDF::PreparedFace &face;         ///< Source geometry.
    const Pixels &pixels;                  ///< Local map stretch.
    uint32_t flags = face.probe_flags();   ///< Native distance paths.
    float min_cos =
        1.0f / sqrtf(1.0f + face.cull_radius_sq()); ///< Native radial cutoff.

    /** @brief Evaluates the face through the visible AA fringe.
     * @tparam ComputeUVs Whether to compute shader registers.
     * @param p Source direction.
     * @param result Source distance and size. */
    template <bool ComputeUVs>
    void distance(const math::Vector &p, SDF::DistanceResult &result) const {
      constexpr float AA = math::TWO_PI_F / W;
      const float stretch = pixels.stretch();
      float cutoff = min_cos;
      uint32_t paths = flags;
      if (stretch * SDF::reject_margin<SDF::Face> < AA) {
        const float z = math::dot(p, face.centroid());
        // tan(r) <= 2r below one radian. Extending the plane radius by
        // that much increases the reciprocal cosine by at most 2r.
        if (z < min_cos && z > 0.0f &&
            (stretch <= AA ||
             z * (stretch + 2.0f * AA * min_cos) >= stretch * min_cos)) {
          cutoff = 1e-6f;
          paths &= SDF::PreparedFace::PROBE_LINEAR;
        }
      }
      face.distance_with_flags<ComputeUVs>(p, result, FLT_MAX, paths, cutoff);
    }
  };

  /** @brief Draw-scoped setup for admitting and rasterizing scan faces. */
  template <int W, int H> struct FaceScan {
    const ColumnBasis *time;           ///< Column-time pose, if active.
    float sweep;                       ///< Basis sweep arc in radians.
    float bounds_margin;               ///< Angular slack for face bounds.
    FaceProjectionColumn *projections; ///< Scratch for per-column projections.
    FacePadTables pads;                ///< Pose-dependent edge padding tables.
    const ClipRegion &clip;            ///< Source clip for face admission.
    const Spacetime::TimeWindow &window; ///< Display time window.
    FaceClipPlanes<W, H>
        clip_planes; ///< Expanded clip planes for bounds culling.

    /** @brief Reserves the basis-dependent scratch for a scan. */
    template <typename PipelineT>
    HS_HOT_INLINE FaceScan(PipelineT &pipeline, Canvas &canvas, Arena &arena,
                           bool reserve_projections)
        : time(column_basis(pipeline, canvas)),
          sweep(time && time->azimuth ? time->sweep_arc : 0.0f),
          bounds_margin(scan_bounds_margin<W>(sweep)),
          projections(reserve_projections && sweep > 0.0f
                          ? new_face_projection_columns<W>(arena)
                          : nullptr),
          pads(FacePadTables::prepare<W, H>(arena, time)),
          clip(source_clip<W, H>(pipeline, canvas)),
          window(canvas.time_window()),
          clip_planes(clip, bounds_margin + SDF::MOVED_AXIS_SLACK) {}

    /** @brief Prepares a face if its projected bounds meet the scan window.
     * @tparam EARLY_LATITUDE Rejects out-of-band faces before pose setup.
     * @param vertices Vertex pool.
     * @param indices Vertex indices of the face.
     * @param storage Reused face storage for this draw.
     * @return Prepared face handle, or nullopt if culled. */
    template <bool EARLY_LATITUDE>
    HS_HOT_INLINE std::optional<SDF::Face>
    admit(std::span<const math::Vector> vertices,
          std::span<const uint16_t> indices, SDF::FaceStorage &storage) const {
      const math::LatitudeGeometry latitude(H);
      if constexpr (EARLY_LATITUDE)
        if (SDF::PreparedFace::phi_band_rejects(vertices, indices, latitude, H,
                                                bounds_margin, &clip))
          return std::nullopt;
      SDF::FaceBoundsPose pose;
      bool culled;
      const bool seeing =
          face_bounds_pose<W, H>(vertices, indices, time, pose, pads.compact,
                                 pads.wide, clip_planes, culled);
      if (culled)
        return std::nullopt;
      SDF::Face face = [&]() HS_HOT_INLINE {
        HS_PROFILE(scan_face_setup);
        return SDF::Face(vertices, indices, storage, latitude, H, &clip,
                         pads.full, bounds_margin, seeing ? &pose : nullptr,
                         EARLY_LATITUDE);
      }();
      const SDF::PreparedFace &shape = face.prepared();
#if HS_ENABLE_TEST_HOOKS
      ++mesh_capture_counters.face_setups;
#endif
      if (shape.culled() ||
          (window.active && !face_meets_window(shape, window, clip)))
        return std::nullopt;
      return face;
    }
  };

  /** @brief Visits visible faces selected for the current pass.
   * @tparam Draw Face callback type.
   * @param mesh Source geometry.
   * @param time Optional face visibility and pass selections.
   * @param window Selects WINDOWED when active, SHARED otherwise.
   * @param draw Receives the face index and its vertex index span. */
  template <typename Draw>
  HS_HOT_INLINE static void
  for_each_drawn_face(const MeshState &mesh, const ColumnBasis *time,
                      const Spacetime::TimeWindow &window, Draw &&draw) {
    const uint8_t *fc = mesh.get_face_counts_data();
    const size_t num_f = mesh.get_face_counts_size();
    const uint16_t *fi = mesh.get_faces_data();
    const uint16_t *fo = mesh.get_face_offsets_data();
    const size_t fi_size = mesh.get_faces_size();
    detail::check_face_offsets(mesh);
    check_face_index_domain(fi, fi_size, mesh.vertices.size());
    const uint8_t *selected_faces = time ? time->mesh.selected_faces : nullptr;
    const uint8_t drawn_face =
        window.active ? detail::FacePass::WINDOWED : detail::FacePass::SHARED;
    for (size_t i = 0; i < num_f; ++i) {
      if (time && !mesh_visible(time->mesh.visible_faces, i))
        continue;
      const size_t count = fc[i];
      // no death case: the host offset audit rejects invalid spans first
      HS_CHECK(static_cast<size_t>(fo[i]) + count <= fi_size,
               "mesh face span exceeds face index array");
      if (selected_faces && selected_faces[i] != drawn_face)
        continue;
      draw(i, std::span<const uint16_t>{fi + fo[i], count});
    }
  }

  /**
   * @brief Shades and rasterizes one constructed face.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @tparam FragmentShaderT Fragment shader callable.
   * @tparam FaceShaderSetupT As draw_impl() takes it.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param shape The face.
   * @param i The face's index in its mesh.
   * @param fragment_shader Shader, as draw_impl() takes it.
   * @param face_shader_setup As draw_impl() takes it.
   * @param time The scan's column-time state; read when @p sweep is positive.
   * @param sweep Arc the scan's column basis turns over the frame, or 0 for
   *        the fixed meridian.
   * @param projections Draw-scoped column projection storage.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  HS_HOT_INLINE static void
  raster_face(PipelineT &pipeline, Canvas &canvas,
              const SDF::PreparedFace &shape, size_t i,
              FragmentShaderT &fragment_shader,
              FaceShaderSetupT &face_shader_setup, const ColumnBasis *time,
              float sweep, FaceProjectionColumn *projections) {
#if HS_ENABLE_TEST_HOOKS
    face_audit_index = i;
#endif
    if constexpr (std::is_same_v<FaceShaderSetupT, std::nullptr_t>) {
      auto wrapper = face_index_shader(i, fragment_shader);
      FragmentShaderRef raster_shader = wrapper;
      {
        HS_PROFILE(scan_mesh_raster);
        if (sweep > 0.0f)
          rasterize_face_column_time<W, H, PipelineT, false>(
              pipeline, canvas, shape, raster_shader, *time, projections);
        else
          rasterize_face<W, H, PipelineT, false>(pipeline, canvas, shape,
                                                 raster_shader);
      }
    } else {
      face_shader_setup(i, shape.inradius());
      {
        HS_PROFILE(scan_mesh_raster);
        if (sweep > 0.0f)
          rasterize_face_column_time<W, H, PipelineT, true>(
              pipeline, canvas, shape, fragment_shader, *time, projections);
        else
          rasterize_face<W, H, PipelineT, true>(pipeline, canvas, shape,
                                                fragment_shader);
      }
    }
  }

  /**
   * @brief Rasterizes one face a deformation scan draws alone, from its
   *        copy's own vertices.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @tparam FragmentShaderT Fragment shader callable.
   * @tparam FaceShaderSetupT As draw_impl() takes it.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas, its render-x window open on the copy's
   *        arm.
   * @param copy The face copy.
   * @param fragment_shader Shader, as draw_impl() takes it.
   * @param arena Arena for the face's scratch.
   * @param face_shader_setup As draw_impl() takes it.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  HS_HOT_FLASH_MEMBER static void
  draw_face_copy(PipelineT &pipeline, Canvas &canvas, const FaceArmCopy &copy,
                 FragmentShaderT &fragment_shader, Arena &arena,
                 FaceShaderSetupT &face_shader_setup) {
    check_canvas_dims<W, H>(canvas);
    check_pipeline_prepared(pipeline, canvas);
    math::TrigLUT<W, H>::ensure();
    ScratchScope scope(arena);
    SDF::FaceStorage &storage = *new_face_storage(arena);
    const FaceScan<W, H> scan(pipeline, canvas, arena, false);
    auto face = scan.template admit<false>({copy.vertices, copy.count},
                                           {copy.indices, copy.count}, storage);
    if (!face)
      return;
    auto *projections =
        scan.sweep > 0.0f ? new_face_projection_columns<W>(arena) : nullptr;
    raster_face<W, H>(pipeline, canvas, face->prepared(), copy.face,
                      fragment_shader, face_shader_setup, scan.time, scan.sweep,
                      projections);
  }

  /**
   * @brief Rasterizes a mesh, or the one face a deformation scan draws
   *        alone or sweeps.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @tparam FragmentShaderT Fragment shader callable.
   * @tparam FaceShaderSetupT As draw_impl() takes it.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param mesh The mesh.
   * @param fragment_shader Shader, as draw_impl() takes it.
   * @param scratch_arena Arena supplying per-face SDF::PreparedFace scratch storage.
   * @param bake Optional congruence-class bake for this mesh.
   * @param face_shader_setup As draw_impl() takes it.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  HS_HOT_INLINE static void
  dispatch(PipelineT &pipeline, Canvas &canvas, const MeshState &mesh,
           FragmentShaderT &fragment_shader, Arena &scratch_arena,
           const MeshOps::MeshClassBake *bake,
           FaceShaderSetupT &face_shader_setup) {
    if constexpr (pulls_back_per_pixel<PipelineT>) {
      draw_mapped<W, H>(pipeline, canvas, mesh, fragment_shader, scratch_arena,
                        face_shader_setup);
    } else if constexpr (pulls_back_world<PipelineT>) {
      for_each_pulled_copy<W, H>(pipeline, canvas, [&](ScanRef &ref, auto &) {
        dispatch<W, H>(ref, canvas, mesh, fragment_shader, scratch_arena, bake,
                       face_shader_setup);
      });
    } else {
      if constexpr (std::is_same_v<FragmentShaderT, FragmentShaderRef>)
        check_fragment_shader(fragment_shader);
      const ColumnBasis *own = canvas.column_basis();
      if (own)
        check_mesh_pass(own->mesh, mesh.num_faces(), mesh.vertices.size());
      if (own && own->mesh.face_sweep)
        draw_face_sweep<W, H>(pipeline, canvas, *own->mesh.face_sweep,
                              fragment_shader, scratch_arena,
                              face_shader_setup);
      else if (own && own->mesh.face_copy)
        draw_face_copy<W, H>(pipeline, canvas, *own->mesh.face_copy,
                             fragment_shader, scratch_arena, face_shader_setup);
      else
        draw_impl<W, H>(pipeline, canvas, mesh, fragment_shader, scratch_arena,
                        bake, face_shader_setup);
    }
  }

  /**
   * @brief Erases a mesh fragment shader into a scan's column shader.
   * @tparam FragmentShaderT Fragment shader callable.
   * @param shader The shader; must outlive the result.
   * @return A time-aware column shader when @p shader reads its column's
   *         sweep time, else a plain one.
   */
  template <typename FragmentShaderT>
  static ColumnShader column_shader(FragmentShaderT &shader) {
    if constexpr (std::is_same_v<FragmentShaderT, FragmentShaderRef>)
      return ColumnShader(shader);
    else if constexpr (Spacetime::reads_time<FragmentShaderT,
                                             const math::Vector &, Fragment &>)
      return ColumnShader(TimedShaderRef(shader));
    else
      return ColumnShader(FragmentShaderRef(shader));
  }

  /**
   * @brief The columns of a column pair that a set of runs admits.
   * @tparam W Canvas width in pixels.
   * @param pieces Admitted column runs.
   * @param c The pair's first column, in [0, W / 2).
   * @return One single-column run per admitted column of the pair.
   */
  template <int W>
  static WindowPieces column_pair_pieces(const WindowPieces &pieces, int c) {
    WindowPieces pair;
    for (int arm = 0; arm < 2; ++arm) {
      const int x = c + arm * (W / 2);
      if (pieces_hold(pieces, x)) {
        pair.lo[pair.count] = x;
        pair.hi[pair.count++] = x + 1;
      }
    }
    return pair;
  }

  /**
   * @brief Rasterizes a mesh through a pipeline whose world stages include
   *        one with a per-pixel inverse.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Typed pipeline satisfying Scan::pulls_back_per_pixel.
   * @tparam FragmentShaderT Fragment shader callable.
   * @tparam FaceShaderSetupT As draw_impl() takes it.
   * @param pipeline Pipeline whose leading world stages move the mesh.
   * @param canvas Destination canvas.
   * @param mesh The mesh.
   * @param fragment_shader Shader, as draw_impl() takes it; receives the
   *        pulled-back direction.
   * @param scratch_arena Arena for each face's scratch.
   * @param face_shader_setup As draw_impl() takes it.
   * @details Each face the canvas's mesh pass selects scans every pixel of the
   * clip and render-x window along its pulled-back direction, its distance
   * scaled by the stages' stretch there (rasterize_mapped()). A swept face
   * stands at each column pair's sweep time and scans that pair alone. A
   * congruence-class bake is not read; every face takes its exact distance.
   * The canvas's column-time rotation applies, its birth fraction and drift do
   * not.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  HS_FLASH_MEMBER static void
  draw_mapped(PipelineT &pipeline, Canvas &canvas, const MeshState &mesh,
              FragmentShaderT &fragment_shader, Arena &scratch_arena,
              FaceShaderSetupT &face_shader_setup) {
    check_canvas_dims<W, H>(canvas);
    check_pipeline_prepared(pipeline, canvas);
    if constexpr (std::is_same_v<FragmentShaderT, FragmentShaderRef>)
      check_fragment_shader(fragment_shader);
    ColumnBasis rotation;
    const ColumnBasis *time =
        detail::rotation_only(canvas.column_basis(), rotation);
    if (time)
      check_mesh_pass(time->mesh, mesh.num_faces(), mesh.vertices.size());
    math::TrigLUT<W, H>::ensure();
    const math::LatitudeGeometry latitude(H, 0.0f, math::PI_F);
    const Spacetime::TimeWindow &window = canvas.time_window();
    const WindowPieces pieces =
        window_pieces<W>(canvas.clip().x_clip(), window);
    for_each_mapped_copy<W, H>(
        pipeline, canvas, time, [&](auto &pixels, auto &tail) {
          ScratchScope scope(scratch_arena);
          SDF::FaceStorage &storage = *new_face_storage(scratch_arena);
          const auto scan_face = [&](std::span<const math::Vector> vertices,
                                     std::span<const uint16_t> indices,
                                     size_t index,
                                     const WindowPieces &columns) {
            const SDF::Face face(vertices, indices, storage, latitude, H,
                                 nullptr, nullptr, 2.0f * math::PI_F / W);
            if (face.prepared().culled())
              return;
            const MappedFace<W, std::remove_cvref_t<decltype(pixels)>> probe{
                face.prepared(), pixels};
#if HS_ENABLE_TEST_HOOKS
            face_audit_index = index;
#endif
            if constexpr (std::is_same_v<FaceShaderSetupT, std::nullptr_t>) {
              auto wrapper = face_index_shader(index, fragment_shader);
              rasterize_mapped<W, H, true>(pixels, tail, canvas, probe,
                                           FragmentShaderRef(wrapper), false,
                                           columns);
            } else {
              face_shader_setup(index, face.prepared().inradius());
              rasterize_mapped<W, H, true>(pixels, tail, canvas, probe,
                                           column_shader(fragment_shader),
                                           false, columns);
            }
          };
          if (time && time->mesh.face_sweep) {
            const PoleFaceSweep &sweep = *time->mesh.face_sweep;
            auto *vertices =
                scratch_arena.allocate_n<math::Vector>(sweep.count);
            auto *indices = scratch_arena.allocate_n<uint16_t>(sweep.count);
            for (size_t k = 0; k < sweep.count; ++k)
              indices[k] = static_cast<uint16_t>(k);
            for (int c = 0; c < W / 2; ++c) {
              const WindowPieces pair = column_pair_pieces<W>(pieces, c);
              if (pair.count == 0)
                continue;
              const float t = Spacetime::SamplingSurface<W>::time(c);
              for (size_t k = 0; k < sweep.count; ++k)
                vertices[k] = sweep.paths[k].at(t).normalized();
              scan_face({vertices, sweep.count}, {indices, sweep.count},
                        sweep.face, pair);
            }
            return;
          }
          if (time && time->mesh.face_copy) {
            const FaceArmCopy &copy = *time->mesh.face_copy;
            scan_face({copy.vertices, copy.count}, {copy.indices, copy.count},
                      copy.face, pieces);
            return;
          }
          for_each_drawn_face(
              mesh, time, window,
              [&](size_t i, std::span<const uint16_t> indices) {
                scan_face({mesh.vertices.data(), mesh.vertices.size()}, indices,
                          i, pieces);
              });
        });
  }

  /**
   * @brief Rasterizes a face a deformation scan sweeps, one column pair at a
   *        time, each pair's face standing as at its sweep time.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @tparam FragmentShaderT Fragment shader callable.
   * @tparam FaceShaderSetupT As draw_impl() takes it.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param sweep The face and its vertex paths.
   * @param fragment_shader Shader, as draw_impl() takes it.
   * @param arena Arena for the face's fits and per-column state.
   * @param face_shader_setup As draw_impl() takes it, run per column pair
   *        with the face's size there.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  HS_HOT_FLASH_MEMBER static void
  draw_face_sweep(PipelineT &pipeline, Canvas &canvas,
                  const PoleFaceSweep &sweep, FragmentShaderT &fragment_shader,
                  Arena &arena, FaceShaderSetupT &face_shader_setup) {
    HS_PROFILE(scan_face_sweep);
    check_canvas_dims<W, H>(canvas);
    check_pipeline_prepared(pipeline, canvas);
    math::TrigLUT<W, H>::ensure();
    ScratchScope scope(arena);
    SweptFace<W, H> face(sweep, arena);
#if HS_ENABLE_TEST_HOOKS && defined(HS_SCAN_METRICS)
    const size_t near = hs::g_scan_metrics.shade_candidates;
#endif
    if constexpr (std::is_same_v<FaceShaderSetupT, std::nullptr_t>) {
      auto wrapper = face_index_shader(sweep.face, fragment_shader);
      FragmentShaderRef raster_shader = wrapper;
      scan_swept_face<W, H>(pipeline, canvas, sweep, face, raster_shader,
                            face_shader_setup);
    } else {
      scan_swept_face<W, H>(pipeline, canvas, sweep, face, fragment_shader,
                            face_shader_setup);
    }
#if HS_ENABLE_TEST_HOOKS && defined(HS_SCAN_METRICS)
    mesh_capture_counters.sweep_pixels +=
        hs::g_scan_metrics.shade_candidates - near;
#endif
  }

  /**
   * @brief Scans a swept face column pair by column pair.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @tparam FragmentShaderT Fragment shader callable.
   * @tparam FaceShaderSetupT As draw_impl() takes it.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param sweep The face and its vertex paths.
   * @param face The face, fitted over the frame.
   * @param fragment_shader Shader invoked per covered pixel.
   * @param face_shader_setup As draw_impl() takes it, run per column pair
   *        with the face's size there.
   * @details Each column pair the clip admits on an arm the face can reach
   * (SweepWedge) stands the face at its sweep time (SweptFace::column()),
   * which bounds the pair's rows; each admitted arm's rows probe the
   * standing face along the pair's rotated basis and shade as the face
   * rasterizer shades, a time-aware shader at the pair's sweep time.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  HS_HOT_FLASH_MEMBER static void
  scan_swept_face(PipelineT &pipeline, Canvas &canvas,
                  const PoleFaceSweep &sweep, SweptFace<W, H> &face,
                  FragmentShaderT &fragment_shader,
                  FaceShaderSetupT &face_shader_setup) {
    const ColumnBasis &time = *column_basis(pipeline, canvas);
    const auto &cr = source_clip<W, H>(pipeline, canvas);
    const WindowPieces clip =
        window_pieces<W>(cr.x_clip(), canvas.time_window());
    const SweepWedge wedge =
        SweepWedge::of(sweep, SWEEP_ROW_REACH<W> + time.sweep_arc);
    constexpr bool TIMED_SHADER =
        Spacetime::reads_time<FragmentShaderT, const math::Vector &,
                              Fragment &>;
    SDF::DistanceResult res;
    Fragment frag;
    for (int x = 0; x < W / 2; ++x) {
      const int arms = wedge.arms(time.azimuth[x], pieces_hold(clip, x),
                                  pieces_hold(clip, x + W / 2));
      if (!arms)
        continue;
#if HS_ENABLE_TEST_HOOKS
      ++mesh_capture_counters.sweep_tests;
#endif
      SDF::Bounds rows[2];
      bool stands;
      {
        HS_PROFILE(scan_sweep_column);
        stands = face.column(time, x, arms, rows);
      }
      if (!stands)
        continue;
      if constexpr (!std::is_same_v<FaceShaderSetupT, std::nullptr_t>)
        face_shader_setup(sweep.face, face.size());
      // A time-aware shader shades at the pair's time while its state moves.
      [[maybe_unused]] const bool per_column =
          shades_per_column<TIMED_SHADER>(fragment_shader);
      const math::Vector &e = time.azimuth[x];
      const math::Vector &v = time.up[x];
      [[maybe_unused]] bool counted = false;
      for (int arm = 0; arm < 2; ++arm) {
        int y_lo, y_hi;
        if (rows[arm].y_min > rows[arm].y_max ||
            !clamp_rows_to_clip(rows[arm], cr, y_lo, y_hi))
          continue;
#if HS_ENABLE_TEST_HOOKS
        mesh_capture_counters.sweep_columns += !counted;
        counted = true;
        mesh_capture_counters.sweep_rows +=
            static_cast<size_t>(y_hi - y_lo + 1);
#endif
        const int column = x + arm * (W / 2);
        const float side = arm == 0 ? 1.0f : -1.0f;
        for (int y = y_lo; y <= y_hi; ++y) {
          const float sp = side * math::TrigLUT<W, H>::sin_phi[y];
          const float cp = math::TrigLUT<W, H>::cos_phi[y];
          const math::Vector p = basis_direction(e, v, sp, cp);
#if HS_ENABLE_TEST_HOOKS
          ++mesh_capture_counters.sweep_probes;
#endif
          face.probe(p, res);
          float alpha;
          if (solid_admit<W>(res.dist, alpha))
            shade_span<W, TIMED_SHADER, false, true>(
                pipeline, canvas, column, x, 1, y, p, res, frag,
                fragment_shader, alpha, 0.0f, per_column);
        }
      }
    }
  }

  /**
   * @brief Rasterizes every face of a mesh.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type (deduced; pass a Scan::ScanRef to erase the sink).
   * @tparam FragmentShaderT Per-pixel shader type.
   * @tparam FaceShaderSetupT Optional per-face shader setup callable.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param mesh Mesh providing vertices, face counts, indices, and offsets.
   * @param fragment_shader Shader invoked per covered pixel; without
   *                        @p face_shader_setup it receives the face index in
   *                        register v2. v2 is a float, so the index is exact
   *                        only up to 2^24 faces.
   * @param scratch_arena Arena supplying per-face SDF::PreparedFace scratch storage.
   * @param bake Optional congruence-class bake for this mesh (null = exact
   *        distance path for every face). When present, each face is
   *        aligned to its canonical class shape after construction and the
   *        class distance LUT is bound for the probe loop.
   * @param face_shader_setup Optional callback receiving the face index and
   *        size, run before each scan of a face, possibly several times per frame
   *        and per column pair for a swept face. When supplied, the shader is
   *        invoked directly with only v1 refreshed per pixel, so the index and
   *        size reach it only through what the callback hoists. The fragment
   *        persists across pixels, so the shader must write frag.color
   *        unconditionally.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  HS_NOINLINE_NOCLONE static void
  draw_impl(PipelineT &pipeline, Canvas &canvas, const MeshState &mesh,
            FragmentShaderT &fragment_shader, Arena &scratch_arena,
            const MeshOps::MeshClassBake *bake,
            FaceShaderSetupT &face_shader_setup) {
    check_canvas_dims<W, H>(canvas);
    check_pipeline_prepared(pipeline, canvas);
    ScratchScope scope(scratch_arena);
    auto *storage = new_face_storage(scratch_arena);
    math::TrigLUT<W, H>::ensure();
    const FaceScan<W, H> scan(pipeline, canvas, scratch_arena, true);

    const size_t num_f = mesh.get_face_counts_size();

    // An unbound bake is treated as none; records are indexed by face order.
    if (bake && !bake->face_recs.is_bound())
      bake = nullptr;
    HS_CHECK(!bake || bake->face_recs.size() == num_f,
             "mesh class bake face count disagrees with the mesh");

    const std::span<const math::Vector> verts(mesh.vertices.data(),
                                              mesh.vertices.size());
    for_each_drawn_face(
        mesh, scan.time, scan.window,
        [&](size_t i, std::span<const uint16_t> indices) {
          auto face = scan.template admit<true>(verts, indices, *storage);
          if (!face)
            return;
          const SDF::PreparedFace &shape = face->prepared();

          if (bake) {
            const MeshOps::FaceClassRec &rec = bake->face_recs[i];
            if (rec.class_id != MeshOps::NO_CLASS) {
              HS_CHECK(rec.class_id < bake->classes.size(),
                       "mesh class bake face record names an unknown class");
              const MeshOps::CongruenceClass &cls = bake->classes[rec.class_id];
              if (cls.lut.data && cls.n_verts == shape.vertex_count())
                face->bind_class_lut(&cls.lut, cls.canon_xy, rec.vert_offset,
                                     rec.reflected != 0);
            }
          }

          raster_face<W, H>(pipeline, canvas, shape, i, fragment_shader,
                            face_shader_setup, scan.time, scan.sweep,
                            scan.projections);
        });
  }

public:
  /**
   * @brief Rasterizes a mesh through the type-erased fragment shader path.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param mesh Mesh providing vertices, face counts, indices, and offsets.
   * @param fragment_shader Shader invoked per covered pixel; receives the
   *        face index in register v2.
   * @param scratch_arena Arena supplying per-face SDF::PreparedFace scratch storage.
   * @param bake Optional congruence-class bake for this mesh.
   */
  template <int W, int H, typename PipelineT>
  static void draw(PipelineT &pipeline, Canvas &canvas, const MeshState &mesh,
                   FragmentShaderRef fragment_shader, Arena &scratch_arena,
                   const MeshOps::MeshClassBake *bake = nullptr) {
    std::nullptr_t face_shader_setup = nullptr;
    dispatch<W, H>(pipeline, canvas, mesh, fragment_shader, scratch_arena, bake,
                   face_shader_setup);
  }

  /**
   * @brief Rasterizes a mesh with an inlinable per-face fragment shader.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param mesh Mesh providing vertices, face counts, indices, and offsets.
   * @tparam FragmentShaderT Fragment shader callable.
   * @tparam FaceShaderSetupT Callable `void(size_t face, float size)`.
   * @param fragment_shader Shader invoked per covered pixel; must write
   *        frag.color unconditionally.
   * @param scratch_arena Arena supplying per-face SDF::PreparedFace scratch storage.
   * @param bake Optional congruence-class bake for this mesh.
   * @param face_shader_setup Non-null callback run before each face scan,
   *        possibly several times per frame and per column pair for swept faces.
   */
  template <int W, int H, typename PipelineT, typename FragmentShaderT,
            typename FaceShaderSetupT>
  static void
  draw_specialized(PipelineT &pipeline, Canvas &canvas, const MeshState &mesh,
                   FragmentShaderT &fragment_shader, Arena &scratch_arena,
                   const MeshOps::MeshClassBake *bake,
                   FaceShaderSetupT &face_shader_setup) {
    FunctionRef<void(size_t, float)> erased_setup = face_shader_setup;
    // the erasure hides a null setup from draw_impl's nullptr_t branch
    HS_CHECK(erased_setup, "Scan::Mesh::draw_specialized requires a non-null "
                           "face_shader_setup");
    dispatch<W, H>(pipeline, canvas, mesh, fragment_shader, scratch_arena, bake,
                   erased_setup);
  }

  /**
   * @brief Rasterizes a mesh shaded from a per-face blended-ramp table.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PipelineT Plotting pipeline type.
   * @tparam ShadingT Table exposing `const BakedPalette &ramp_for(size_t)`.
   * @param pipeline Filter pipeline applied on plot.
   * @param canvas Target canvas.
   * @param mesh Mesh to rasterize, already in camera space.
   * @param shading Per-face ramp table (an Animation::OpLeg::Shading).
   * @param gain Edge-distance shading gain, divided by the face size.
   * @param alpha Coverage applied to every fragment.
   * @param scratch_arena Arena backing the scan's per-face buffers.
   * @details The ramp and gradient scale resolve once per face. A table
   * carrying its crossfade endpoints (`bank` and `blend_face`) moves each
   * column-time column along the crossfade from the weight drawn a frame ago.
   */
  template <int W, int H, typename PipelineT, typename ShadingT>
  static void draw_opleg_shading(PipelineT &pipeline, Canvas &canvas,
                                 const MeshState &mesh, const ShadingT &shading,
                                 float gain, float alpha,
                                 Arena &scratch_arena) {
    FacePaletteShader fragment_shader;
    fragment_shader.set_alpha(alpha);
    auto select_face = [&](size_t fi, float size) {
      fragment_shader.set_palette(&shading.ramp_for(fi));
      if constexpr (requires { shading.blend_face(fragment_shader, fi); }) {
        if (shading.bank)
          shading.blend_face(fragment_shader, fi);
      }
      fragment_shader.scale = size > math::TOLERANCE ? gain / size : 0.0f;
    };
    draw_specialized<W, H>(pipeline, canvas, mesh, fragment_shader,
                           scratch_arena, nullptr, select_face);
  }
};
HS_O3_END

} // namespace Scan
