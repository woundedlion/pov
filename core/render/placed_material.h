/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cstdint>
#include <new>
#include <optional>
#include <utility>
#include "core/math/pixel_mapping.h"
#include "core/memory.h"
#include "core/platform/platform.h"
#include "core/render/scan/shader.h"
#include "core/render/shading.h"
#include "core/render/spacetime/field.h"

/**
 * @file placed_material.h
 * @brief A prepared pullback pipeline bound as a material that draws sample
 * at local unit directions, with adapters for full-screen fields and surface
 * strokes drawn through a placement.
 * @details A material holds one live prepared frame and re-prepares it in
 * place when a draw asks for another sweep time.
 */

namespace Render {

/** @brief Draw traversal a material preparation serves. */
enum class MaterialTraversal : uint8_t {
  FIELD, ///< Full-screen field columns.
  PLOT,  ///< Plot edge-column visits.
  SCAN,  ///< Scanned stroke pixels.
};

/** @brief Material preparations by traversal. */
struct MaterialPreparations {
  uint32_t field = 0; ///< Field traversal preparations.
  uint32_t plot = 0;  ///< Plot traversal preparations.
  uint32_t scan = 0;  ///< Scan traversal preparations.
};

/**
 * @brief A prepared pullback pipeline sampled at local unit directions, one
 *        sweep time at a time, in scratch storage.
 * @tparam PipelineT Pullback pipeline with a modulation stack.
 * @tparam Owner Effect type binding the pipeline's modulation stack.
 * @tparam Interval Frame-interval sampler offering `at_into`.
 * @details at() prepares the frame and binds its modulation stack only when
 * the held sweep time differs. A sample borrows the held frame, so a caller
 * finishes every sample of one time before asking for another.
 */
template <typename PipelineT, typename Owner, typename Interval>
class Material {
  static_assert(PipelineT::MODULATION_STACK,
                "Material: the pipeline must bind a modulation stack");

public:
  using Frame = typename PipelineT::Frame; ///< Prepared pipeline frame.
  /// Modulation stack bound to the held frame.
  using Bound = decltype(PipelineT::template bind_modulation_stack<Owner>(
      std::declval<const Frame &>()));

  /**
   * @brief Reserves the frame storage.
   * @param interval Frame interval; must outlive the material.
   * @param arena Scratch arena; the storage lives until its scope closes.
   * @param counts Receives one count per preparation.
   */
  Material(const Interval &interval, Arena &arena, MaterialPreparations &counts)
      : interval(interval), frame(arena.allocate_n<Frame>(1)), counts(counts) {}
  /** @brief Destroys the held frame, if any. */
  ~Material() {
    if (held)
      frame->~Frame();
  }
  Material(const Material &) = delete;
  Material &operator=(const Material &) = delete;

  /**
   * @brief The material at a sweep time, prepared only when another time is
   *        held.
   * @tparam T Traversal the preparation is counted against.
   * @param t Frame fraction in [0, 1].
   * @return This material, holding @p t.
   */
  template <MaterialTraversal T> HS_HOT_INLINE const Material &at(float t) {
    if (!held || t != time)
      prepare<T>(t);
    return *this;
  }

  /** @brief The held prepared frame.
   * @return The frame at held_time(). */
  const Frame &prepared() const { return *frame; }

  /** @brief The held frame's bound evaluator, for one scan column.
   * @return PipelineT::scan_evaluator() over the bound stack. */
  auto evaluator() const {
    return PipelineT::scan_evaluator(
        [this]() -> const Bound & { return *bound; });
  }

  /** @brief Straight-alpha material at a local direction.
   * @param local Unit local direction.
   * @return The material at the held time. */
  HS_HOT_INLINE Color4 shade(const math::Vector &local) const {
    return PipelineT::shade(local, *frame, evaluator()());
  }

  /**
   * @brief A display column's shader under a placement prepared at the held
   *        time.
   * @tparam W,H Canvas dimensions.
   * @tparam AtTime Prepared placement type.
   * @param at Placement prepared at held_time().
   * @param x Canvas column.
   * @param coverage Geometric coverage multiplying material alpha.
   * @return Shader of the column's pixels: a factored meridian taking polar
   *         sine and cosine under a rigid placement over a pipeline with
   *         linear columns, else one pulling each display direction back to
   *         its local direction.
   */
  template <int W, int H, typename AtTime>
  HS_HOT_INLINE auto column(const AtTime &at, int x, float coverage) const {
    if constexpr (AtTime::RIGID && PipelineT::LINEAR_COLUMNS) {
      const math::Quaternion inverse = at.pose().conjugate();
      const math::Vector equator(math::TrigLUT<W, H>::cos_theta(x), 0.0f,
                                 math::TrigLUT<W, H>::sin_theta[x]);
      const auto basis =
          PipelineT::column_basis(*frame, math::rotate(equator, inverse),
                                  math::rotate(math::Y_AXIS, inverse));
      return [this, basis, evaluator = evaluator(), coverage](float sine,
                                                              float cosine) {
        Color4 color =
            PipelineT::shade_column(sine, cosine, *frame, basis, evaluator());
        color.alpha *= coverage;
        return color;
      };
    } else {
      return [this, &at, evaluator = evaluator(),
              coverage](const math::Vector &display) {
        Color4 color =
            PipelineT::shade(at.to_local(display), *frame, evaluator());
        color.alpha *= coverage;
        return color;
      };
    }
  }

  /** @brief The held sweep time.
   * @return Frame fraction of the held frame. */
  float held_time() const { return time; }

private:
  template <MaterialTraversal T> HS_FLASH_MEMBER void prepare(float t) {
    if constexpr (T == MaterialTraversal::FIELD) {
      HS_PROFILE(material_field_prepare);
      prepare_at(t);
      ++counts.field;
    } else if constexpr (T == MaterialTraversal::PLOT) {
      HS_PROFILE(material_plot_prepare);
      prepare_at(t);
      ++counts.plot;
    } else {
      HS_PROFILE(material_scan_prepare);
      prepare_at(t);
      ++counts.scan;
    }
  }

  HS_FLASH_MEMBER void prepare_at(float t) {
    if (held) {
      interval.at_into(frame->ctx, t);
      PipelineT::prepare_into(frame->ctx, &frame->prepared);
    } else {
      ::new (static_cast<void *>(frame)) Frame(interval, t);
      held = true;
    }
    bound.emplace(PipelineT::template bind_modulation_stack<Owner>(*frame));
    time = t;
  }

  const Interval &interval;     ///< Frame interval sampled.
  Frame *frame;                 ///< Scratch storage of the held frame.
  std::optional<Bound> bound;   ///< Stack bound to the held frame.
  MaterialPreparations &counts; ///< Preparation counters.
  float time = 0.0f;            ///< Held frame fraction.
  bool held = false;            ///< The storage holds a prepared frame.
};

/**
 * @brief Binds a pullback pipeline as a material over one frame interval.
 * @tparam PipelineT Pullback pipeline with a modulation stack.
 * @tparam Owner Effect type binding the pipeline's modulation stack.
 * @tparam Interval Frame-interval sampler offering `at_into`.
 * @param interval Frame interval; must outlive the material.
 * @param arena Scratch arena holding the prepared frame until its scope
 *        closes.
 * @param counts Receives one count per preparation.
 * @return The material, holding no prepared frame.
 */
template <typename PipelineT, typename Owner, typename Interval>
Material<PipelineT, Owner, Interval>
material(const Interval &interval, Arena &arena, MaterialPreparations &counts) {
  return Material<PipelineT, Owner, Interval>(interval, arena, counts);
}

/** @brief How a field draw writes the canvas. */
enum class FieldWrite : uint8_t {
  REPLACE, ///< Replaces each visited pixel with the premultiplied material.
  OVER,    ///< Composites the material source-over each visited pixel.
};

/**
 * @brief Draws a material over the display through a placement, preparing
 *        the material and the placement once per admitted sweep time.
 * @tparam W,H Canvas dimensions.
 * @tparam MaterialT Render::Material type.
 * @tparam PlacementT Render::Placement type.
 * @param canvas Destination canvas.
 * @param material Material sampled at local directions.
 * @param placement Placement taking local directions to the display.
 * @param coverage Geometric coverage multiplying material alpha.
 * @param write Write operation: Scan::Shader::draw_column_times() or
 *        Scan::Shader::draw_column_times_over().
 * @details Each column samples the material and the placement at its sweep
 * time, the frame end on a flat surface.
 */
template <int W, int H, typename MaterialT, typename PlacementT>
HS_FLASH_MEMBER void on_field(Canvas &canvas, MaterialT &material,
                              const PlacementT &placement, float coverage,
                              FieldWrite write) {
  using AtTime = typename PlacementT::AtTime;
  std::optional<AtTime> at;
  const auto prepare_time = [&](int c) -> const AtTime & {
    const float t = Spacetime::column_time<W>(c);
    material.template at<MaterialTraversal::FIELD>(t);
    return at.emplace(placement.at(t));
  };
  const auto prepare = [&material, coverage](const AtTime &time, int x) {
    return material.template column<W, H>(time, x, coverage);
  };
  if (write == FieldWrite::REPLACE)
    Scan::Shader::draw_column_times<W, H>(canvas, prepare_time, prepare);
  else
    Scan::Shader::draw_column_times_over<W, H>(canvas, prepare_time, prepare);
}

/**
 * @brief A surface fragment shader sampling a material at the local
 *        direction and sweep time of each sample.
 * @tparam T Traversal the material's preparations are counted against.
 * @tparam MaterialT Render::Material type.
 * @tparam Finish Callable `(const Color4 &material, const Fragment &f)`
 *         returning the fragment color.
 * @param material Material; must outlive the shader.
 * @param finish Combines the material with the fragment's registers.
 * @return Shader `(const math::Vector &local, Fragment &f, float t)` for
 *         Plot draws given local positions and timed Scan strokes.
 */
template <MaterialTraversal T, typename MaterialT, typename Finish>
auto on_surface(MaterialT &material, Finish finish) {
  return [&material, finish](const math::Vector &local, Fragment &f, float t) {
    f.color = finish(material.template at<T>(t).shade(local), f);
  };
}

} // namespace Render
