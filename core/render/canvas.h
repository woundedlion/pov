/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/platform.h"
#include <cstring>
#include <cmath>
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <utility>
#include "core/platform/constants.h"
#include "core/control/preset_host.h"
#include "core/render/clip.h"
#include "core/color/color.h"
#if HS_ENABLE_TEST_HOOKS
#include "core/platform/test_watchdog.h"
#include <cstdlib>
#endif

/**
 * @file canvas.h
 * @brief EffectConfig, the Effect base class, and the Canvas pixel buffer.
 */

/** @brief Presentation timestamps relative to the effect epoch, in microseconds. */
struct PresentationInterval {
  uint64_t t0 = 0; ///< Start of the sweep.
  uint64_t t1 = 0; ///< End of the sweep or flat-preview timestamp.
};

class Canvas;
namespace Scan {
struct ColumnBasis;
}

/**
 * @brief Construction-time flags for an Effect.
 * @details Defaults enable column strobing for a band-clippable effect.
 */
struct EffectConfig {
  bool strobe = true;   /**< POV column strobe (Effect::strobe_columns). */
  bool persist = false; /**< Copy previous frame forward (persists_pixels). */
  bool full_frame = false; /**< Force full-canvas render (needs_full_frame). */
  bool reads_outside_band =
      false; /**< Frame generation samples pixels outside the display band. */
  /**
   * @brief A terminal stage writes every display pixel each frame, so a new
   *        Canvas keeps the buffer's stale pixels for that stage to read.
   */
  bool replaces_frame = false;
  bool can_skip_frames =
      false; /**< Advances missed steps without rasterizing. */
  /**
   * @brief Render-bound expansion the effect's filters need, in pixels
   *        (ClipRegion::margin). Raised to cover the ClipRegion default and
   *        required_margin.
   */
  int margin = ClipRegion{}.margin;
  int required_margin = 0; /**< Folded minimum filter tap coverage. */
};

/**
 * @brief Base class for all visual effects.
 * @details Manages double buffering, persistence, and provides an interface for
 * drawing a frame. The parameter registry (ParamHost) and preset controller
 * (PresetHost) come in through the base chain.
 */
class Effect : public PresetHost {
  friend class Canvas;
  friend class TimeWindowScope;

public:
  /// Per-frame callback run as a Canvas opens, before the stale-pixel clear.
  using BufferReadyHook = void (*)(Effect &);
  /// Per-frame callback run as a Canvas closes, before the frame is queued.
  using BufferCompleteHook = void (*)(Canvas &);

  bool debug_visuals = false; /**< Flag to enable visual debugging overlays. */
#if HS_ENABLE_TEST_HOOKS
  /** @brief Forces the whole-buffer clear, for clip-clear parity tests. */
  bool force_full_buffer_clear = false;
#endif

  /**
   * @brief Constructs an Effect instance.
   * @param W The width (resolution) of the effect, in [1, MAX_W].
   * @param H The height (resolution) of the effect, in [1, MAX_H].
   * @param cfg Construction-time behavior flags; see EffectConfig. Defaults to
   *        a plain band-clippable effect.
   */
  HS_FLASH_MEMBER Effect(int W, int H, EffectConfig cfg = {})
      : persist_pixels(cfg.persist), full_frame(cfg.full_frame),
        reads_outside_band(cfg.reads_outside_band),
        replaces_frame(cfg.replaces_frame), strobe(cfg.strobe),
        skip_frames(cfg.can_skip_frames), frame_width(W), frame_height(H),
        required_margin(W == 1 ? 0 : cfg.required_margin) {
    HS_CHECK(W > 0 && W <= MAX_W && H > 0 && H <= MAX_H,
             "Effect dimensions %d x %d are outside 1..%d x 1..%d", W, H, MAX_W,
             MAX_H);
    // Single-live-Effect precondition: every Effect aliases the same two static
    // buffers, so a second live instance corrupts both frames.
    HS_CHECK(
        !s_alive,
        "Effect: a second Effect was constructed while one is still alive; "
        "buffer_a/buffer_b are shared static storage (one live Effect only)");
    s_alive = true;
    presentation = {};
    clear_buffers();
    clip_region.w = W;
    clip_region.h = H;
    clip_region.y_end = H;
    clip_region.x_end = W;
    const int widened =
        std::max({cfg.margin, clip_region.margin, required_margin});
    // A one-column canvas is already fully covered and has no representable
    // positive cylindrical margin.
    set_margin(W == 1 ? 0 : widened);
  }

  /**
   * @brief Destroys the Effect instance.
   * @details Clears the single-live-Effect guard so the next construction is
   * admitted.
   */
  virtual ~Effect() { s_alive = false; }

  /**
   * @brief Post-construction initialization. Override to move heavy
   * setup logic here.
   */
  virtual void __attribute__((noinline)) init() {}

  /**
   * @brief Abstract method to be implemented by derived classes to generate a
   * frame of graphics data.
   */
  virtual void draw_frame() = 0;

  /** @brief Sets this draw's effect-relative presentation timestamps.
   * @param interval Start and end of the target display sweep. */
  void set_presentation_interval(PresentationInterval interval) {
    presentation = interval;
  }

  /**
   * @brief POV-display strobe control: whether each LED column is blanked to
   *        black immediately after it is shown. Governs inter-column strip
   *        behavior, not framebuffer contents (that is `persist_pixels`).
   * @return true to strobe (each column a sharp slice with dark gaps); false to
   *         persist the lit column until the next overwrites it.
   */
  [[nodiscard]] bool strobe_columns() const { return strobe; }

  /**
   * @brief Whether this effect must render the FULL canvas rather than be
   *        clipped to its segment band (device segment or simulator worker).
   * @return True for an effect whose output can cross segment boundaries;
   *         false (the default) when each segment can render independently.
   */
  [[nodiscard]] bool needs_full_frame() const { return full_frame; }

  /**
   * @brief Whether this effect copies its previous frame forward (trails/decay).
   * @return True when persist_pixels is set.
   */
  [[nodiscard]] bool persists_pixels() const { return persist_pixels; }

  /** @brief Whether the effect can advance skipped frames without drawing.
   * @return True when the driver can schedule a target beyond the next frame. */
  [[nodiscard]] bool can_skip_frames() const { return skip_frames; }

  /**
   * @brief The effect's current clip region (display band + render margin).
   * @return Const reference to the clip region; mutate only through set_clip(),
   *         set_clip_x(), and set_margin(), which enforce its invariants.
   */
  [[nodiscard]] const ClipRegion &clip() const { return clip_region; }

  /** @return Exact cached identity of the current clip. */
  [[nodiscard]] HS_HOT_INLINE ClipRegion::Key<> clip_key() const {
    return render_clip_key;
  }

  /**
   * @brief Driver sets display bounds (which segment this Teensy owns).
   * @param y0 Inclusive start row of the owned segment.
   * @param y1 Exclusive end row of the owned segment.
   * @param x0 Inclusive start column of the owned segment.
   * @param x1 Exclusive end column of the owned segment.
   */
  void set_clip(int y0, int y1, int x0, int x1) {
    check_clip_mutable();
    HS_CHECK(y0 >= 0 && y0 <= y1 && y1 <= clip_region.h && x0 >= 0 &&
                 x0 <= x1 && x1 <= clip_region.w,
             "set_clip band must be non-inverted and within canvas bounds");
    HS_CHECK(!fixed_band ||
                 (y0 == clip_region.y_start && y1 == clip_region.y_end),
             "set_clip cannot move a fixed display band");
    clip_region.y_start = y0;
    clip_region.y_end = y1;
    clip_region.x_start = x0;
    clip_region.x_end = x1;
    update_render_clip();
  }
  /**
   * @brief Update only the horizontal clip band, leaving the y bounds intact.
   * @param x0 Inclusive start column of the horizontal clip band.
   * @param x1 Exclusive end column of the horizontal clip band.
   */
  void set_clip_x(int x0, int x1) {
    check_clip_mutable();
    HS_CHECK(x0 >= 0 && x0 <= x1 && x1 <= clip_region.w,
             "set_clip_x band must be non-inverted and within canvas width");
    clip_region.x_start = x0;
    clip_region.x_end = x1;
    update_render_clip();
  }
  /**
   * @brief Effect sets the render margin for filters that spread taps.
   * @param m Render margin width in pixels.
   * @details The margin must cover the construction-time pipeline requirement
   *          and remain smaller than the cylindrical canvas width.
   */
  void set_margin(int m) {
    check_clip_mutable();
    HS_CHECK(m >= required_margin,
             "render margin is smaller than the pipeline requirement");
    HS_CHECK(m >= 0 && m < clip_region.w,
             "render margin must be in [0, canvas width)");
    clip_region.margin = m;
    update_render_clip();
  }

  /**
   * @brief Retrieves the color of a pixel from the currently displayed buffer.
   * @param x The horizontal coordinate.
   * @param y The vertical coordinate.
   * @return The Pixel color reference.
   * @note An override that applies a per-pixel transform must also override
   *       overrides_get_pixel() to return true.
   */
  virtual const Pixel &get_pixel(int x, int y) const {
    HS_AUDIT_CHECK(x >= 0 && x < frame_width && y >= 0 && y < frame_height);
    return bufs[prev.load(std::memory_order_relaxed)][y * frame_width + x];
  }

  /**
   * @brief Raw base pointer to the currently displayed buffer (row-major,
   *        `width()` stride): `display_buffer()[y * width() + x]` equals
   *        `get_pixel(x, y)` for any effect that does not override `get_pixel`.
   *
   * Valid only until the next `advance_display()` flip. Bypasses any
   * `get_pixel` transform; check `overrides_get_pixel()` first.
   * @return Base pointer of the displayed buffer.
   */
  [[nodiscard]] const Pixel *display_buffer() const {
    return bufs[prev.load(std::memory_order_relaxed)];
  }

  /**
   * @brief Whether this effect overrides get_pixel with a per-pixel transform
   *        that display_buffer() does NOT reflect.
   *
   * When true, readers must use virtual get_pixel() instead of
   * display_buffer().
   * @return True when get_pixel is overridden.
   */
  [[nodiscard]] virtual bool overrides_get_pixel() const { return false; }

  /**
   * @brief Sets the complete-output transition envelope in [0,1].
   * @param value Envelope in [0,1].
   */
  void set_output_envelope(float value) {
    HS_AUDIT_CHECK(std::isfinite(value) && value >= 0.0f && value <= 1.0f,
                   "output envelope must be finite and in [0,1]");
    output_envelope = frac_to_q16(value);
  }

  /**
   * @brief Output transition envelope in 16-bit fixed point.
   * @return Envelope scaled to [0, 65535].
   */
  [[nodiscard]] uint16_t output_envelope_u16() const { return output_envelope; }

  /**
   * @brief Scales a pixel by the output transition envelope.
   * @param pixel Pixel to scale.
   * @return `pixel` with each channel multiplied by the envelope, rounded.
   */
  [[nodiscard]] Pixel apply_output_envelope(const Pixel &pixel) const {
    return Pixel{}.lerp16(pixel, output_envelope);
  }

  /**
   * @brief Gets the width of the effect.
   * @return The width.
   */
  [[nodiscard]] inline int width() const { return frame_width; }
  /**
   * @brief Gets the height of the effect.
   * @return The height.
   */
  [[nodiscard]] inline int height() const { return frame_height; }
  /**
   * @brief Checks whether the queued frame has been picked up for display.
   * @return True when `prev == next` (no frame still waiting to be shown), so
   *         the writer is free to claim the other buffer.
   * @details The acquire load pairs with `advance_display()`'s release store.
   */
  [[nodiscard]] inline bool buffer_free() const {
    return prev.load(std::memory_order_acquire) ==
           next.load(std::memory_order_relaxed);
  }
  /**
   * @brief Installs a callback run once per frame from the Canvas constructor.
   * @param hook Callback to install, or null to disable it.
   * @details Runs after the buffer_free() wait and before `advance_buffer()`
   * and the stale-pixel clear, so a clip it sets governs the clear.
   */
  void set_buffer_ready_hook(BufferReadyHook hook) { buffer_ready_hook = hook; }
  /**
   * @brief Schedules the next draw for a display frame.
   * @param frame One-based frame index in this effect's current display epoch,
   *        or zero for an unscheduled draw.
   * @details Foreground only, while buffer_free() holds. Write in the ready
   * hook or before opening the Canvas with no pending frame.
   */
  void set_scheduled_frame(uint32_t frame) { scheduled_display_frame = frame; }
  /** @brief Logical frame associated with the current draw.
   * @return One-based display frame, or zero for an unscheduled draw.
   * @details ISR reads require an acquired pending buffer. */
  [[nodiscard]] uint32_t scheduled_frame() const {
    return scheduled_display_frame;
  }
  /** @brief One-based display cursor for effects that can skip frames. */
  class DisplayFrameCursor {
    uint32_t next = 1;

  public:
    /** @brief Advances past the current draw.
     * @param due Scheduled display frame or zero for an unscheduled draw.
     * @return Number of undrawn frames to replay before this draw. */
    [[nodiscard]] uint32_t advance(uint32_t due) {
      const uint32_t skipped = due > next ? due - next : 0;
      next += skipped + 1;
      return skipped;
    }
  };

  /**
   * @brief Installs a callback run after drawing, while the previous buffer is
   * still stable.
   * @param hook Callback to install, or null to disable it.
   */
  void set_buffer_complete_hook(BufferCompleteHook hook) {
    buffer_complete_hook = hook;
  }
  /** @brief Guarantees that the driver can scan only the current display
   * rows for this effect's lifetime. */
  void fix_display_band() { fixed_band = true; }
  /**
   * @brief Advances the display buffer pointer to the next queued frame.
   * @details The acquire load pairs with `queue_frame()`'s release store; the
   * release store publishes the flip (and any preceding display-window update)
   * to `buffer_free()`.
   */
  inline void advance_display() {
    advance_display_if([] { return true; });
  }
  /**
   * @brief Publishes a queued frame when its acquired metadata is accepted.
   * @param ready Predicate called only while a completed frame is pending.
   * @details A rejected frame remains queued; its metadata stays writer-owned
   * until queue_frame() and stable until the release store to prev.
   */
  template <typename Ready> inline void advance_display_if(Ready ready) {
    const int n = next.load(std::memory_order_acquire);
    if (n != prev.load(std::memory_order_relaxed) && ready())
      prev.store(n, std::memory_order_release);
  }

protected:
  /** @brief Whole-output transition envelope; 65535 is unattenuated. */
  uint16_t output_envelope = 65535u;

private:
  /**
   * @brief Flag indicating if the previous frame's pixels should be copied to
   * the new buffer (for trails/decay).
   */
  const bool persist_pixels;
  /**
   * @brief Full-canvas render gate (see needs_full_frame()).
   */
  const bool full_frame;
  /** @brief Whether frame generation samples pixels outside the display band. */
  const bool reads_outside_band;
  /** @brief Whether a terminal stage writes every display pixel each frame
   *  (EffectConfig::replaces_frame). */
  const bool replaces_frame;
  /**
   * @brief POV column-strobe flag (see strobe_columns()); set at construction.
   */
  const bool strobe;
  bool fixed_band = false; ///< Only this latitude band can be scanned.
  const bool
      skip_frames; /**< Effect can advance skipped steps without drawing. */

  /**
   * @brief Advances the drawing buffer pointer to the next available buffer.
   * @details If `persist_pixels` is true, copies the previous frame's content
   * to the new buffer.
   */
  inline void advance_buffer() {
    int c = cur.load(std::memory_order_relaxed) ? 0 : 1;
    // no death case: Canvas rejects nesting and waits for a free buffer.
    HS_CHECK(c != prev.load(std::memory_order_relaxed),
             "advance_buffer: new write buffer is the one the display ISR is "
             "scanning out");
    cur.store(c, std::memory_order_relaxed);
    if (persist_pixels) {
      int last = next.load(std::memory_order_relaxed);
      // no death case: the buffer wait ensures next == prev before advance.
      HS_CHECK(last == prev.load(std::memory_order_relaxed),
               "advance_buffer: trail base is not the last completed frame");
      memcpy(bufs[c], bufs[last], sizeof(Pixel) * frame_width * frame_height);
    }
  }

  /**
   * @brief Queues the newly drawn frame to be displayed.
   * @details The release store pairs with the acquire load in
   * `advance_display()`.
   */
  inline void queue_frame() {
    next.store(cur.load(std::memory_order_relaxed), std::memory_order_release);
  }

  /**
   * @brief Points bufs at the shared static storage and zeroes both buffers.
   */
  HS_FLASH_MEMBER void __attribute__((noinline)) clear_buffers() {
    bufs[0] = buffer_a;
    std::fill_n(bufs[0], MAX_W * MAX_H, Pixel(0, 0, 0));
    bufs[1] = buffer_b;
    std::fill_n(bufs[1], MAX_W * MAX_H, Pixel(0, 0, 0));
  }

  inline void notify_buffer_ready() {
    if (buffer_ready_hook)
      buffer_ready_hook(*this);
  }

  std::atomic<int> prev{0};  /**< Buffer the ISR is currently reading. */
  std::atomic<int> cur{0};   /**< Buffer the main loop is currently writing. */
  std::atomic<int> next{0};  /**< Last completed frame, queued for display. */
  int frame_width;           /**< The width of the effect. */
  int frame_height;          /**< The height of the effect. */
  const int required_margin; /**< Minimum pipeline tap coverage. */
  ClipRegion clip_region; /**< Segment clip region (display + render margin). */
  ClipRegion::XClip render_x_clip{};
  ClipRegion::Key<> render_clip_key{}; ///< Exact cached clip content.
  int render_y_start = 0;
  int render_y_end = 0;
  Spacetime::TimeWindow time_window{}; /**< Open TimeWindowScope, if any. */
  bool canvas_active = false; /**< A Canvas is currently drawing a frame. */

  /** @brief Refreshes the clip identity and cached render bounds. */
  HS_HOT_FLASH_MEMBER void update_render_clip() {
    render_clip_key = clip_region.content_key();
    render_x_clip = clip_region.x_clip();
    render_y_start = clip_region.render_y_start();
    render_y_end = clip_region.render_y_end();
  }

  void check_clip_mutable() const {
    HS_CHECK(!canvas_active, "clip cannot change while a frame is active");
  }
  // Shared static double-buffer storage: at most one Effect live at a time.
  static DMAMEM Pixel
      buffer_a[MAX_W * MAX_H]; /**< Static storage for buffer A (shared). */
  static DMAMEM Pixel
      buffer_b[MAX_W * MAX_H]; /**< Static storage for buffer B (shared). */
  Pixel *bufs[2]; /**< Pointers to the two buffer storage locations. */
  // True while an Effect is live; enforces the single-live-Effect precondition.
  static bool s_alive;
  inline static PresentationInterval presentation{};
  BufferReadyHook buffer_ready_hook = nullptr;
  BufferCompleteHook buffer_complete_hook = nullptr;
  uint32_t frame_number = 0; /**< Number of canvases opened for this effect. */
  uint32_t scheduled_display_frame =
      0; /**< One-based display target, if present. */
};

/**
 * @brief Context class providing a safe, scoped interface to the current
 * drawing buffer.
 * @details Ensures the buffer advances correctly when the object is constructed
 * and queued when destroyed.
 */
class Canvas {
public:
  /**
   * @brief Constructs the Canvas, advancing the effect buffer and clearing
   * whatever of it can still hold stale pixels.
   * @param owner The effect instance owning the buffer.
   */
  HS_HOT_FLASH_MEMBER explicit Canvas(Effect &owner) : effect(owner) {
    HS_CHECK(!effect.canvas_active, "Canvas already active for this Effect");
    wait_for_free_buffer();
    // Hook runs post-wait, pre-clear: the clip it sets governs the clear.
    effect.notify_buffer_ready();
    effect.advance_buffer();
    if (!effect.persist_pixels && !effect.replaces_frame) {
      HS_PROFILE(canvas_clear);
      clear_stale_pixels();
    }
    effect.canvas_active = true;
    ++effect.frame_number;
  }

  /**
   * @brief Destructor. Queues the finished frame to be displayed.
   */
  HS_HOT_FLASH_MEMBER ~Canvas() {
    if (effect.buffer_complete_hook)
      effect.buffer_complete_hook(*this);
    effect.queue_frame();
    effect.canvas_active = false;
  }

  Canvas(const Canvas &) = delete;
  Canvas(Canvas &&) = delete;
  Canvas &operator=(const Canvas &) = delete;
  Canvas &operator=(Canvas &&) = delete;

  /** @brief Identifier of this effect's current frame.
   * @return Number of canvases opened, wrapping at the uint32_t limit. */
  uint32_t frame_number() const { return effect.frame_number; }

  /** @brief Presentation interval supplied by the display or playback driver.
   * @return Effect-relative integer microseconds. */
  PresentationInterval presentation_interval() const {
    return effect.presentation;
  }

  /** @brief Display frame targeted by this draw.
   * @return One-based display frame, or zero for an unscheduled draw. */
  uint32_t scheduled_frame() const { return effect.scheduled_frame(); }

  /**
   * @brief Accesses a pixel in the current drawing buffer by 2D coordinates.
   * @param x The horizontal coordinate.
   * @param y The vertical coordinate.
   * @return Reference to the Pixel.
   */
  inline Pixel &operator()(int x, int y) {
    // Bounds checks are audits, compiled out on device.
    HS_AUDIT_CHECK(x >= 0 && x < effect.frame_width && y >= 0 &&
                   y < effect.frame_height);
    return effect.bufs[effect.cur.load(std::memory_order_relaxed)]
                      [y * effect.frame_width + x];
  }

  /**
   * @brief Accesses a pixel in the previous drawing buffer by 2D coordinates.
   * @param x The horizontal coordinate.
   * @param y The vertical coordinate.
   * @return Copy of the Pixel from the previous frame.
   */
  inline Pixel prev(int x, int y) const {
    HS_AUDIT_CHECK(x >= 0 && x < effect.frame_width && y >= 0 &&
                   y < effect.frame_height);
    return effect.bufs[effect.prev.load(std::memory_order_relaxed)]
                      [y * effect.frame_width + x];
  }

  /**
   * @brief Raw base pointer to the previous-frame buffer (row-major,
   *        `width()` stride): `prev_data()[y * width() + x]` equals
   *        `prev(x, y)`.
   * @return Const base pointer, valid until this Canvas is destroyed.
   */
  [[nodiscard]] inline const Pixel *prev_data() const {
    return effect.bufs[effect.prev.load(std::memory_order_relaxed)];
  }

  /**
   * @brief Raw base pointer to the current drawing buffer (row-major,
   *        `width()` stride): `data()[y * width() + x]` equals
   *        `(*this)(x, y)`.
   * @return Mutable base pointer, valid until this Canvas is destroyed.
   */
  [[nodiscard]] inline Pixel *data() {
    return effect.bufs[effect.cur.load(std::memory_order_relaxed)];
  }

  /**
   * @brief Accesses a pixel in the current drawing buffer by 1D index.
   * @param xy The 1D index.
   * @return Reference to the Pixel.
   */
  inline Pixel &operator()(int xy) {
    HS_AUDIT_CHECK(xy >= 0 && xy < effect.frame_width * effect.frame_height);
    return effect.bufs[effect.cur.load(std::memory_order_relaxed)][xy];
  }

  /**
   * @brief Whether the drawing buffer still holds the frame it last showed.
   * @return True when the effect's terminal stage replaces every display
   *         pixel and the Canvas skipped the stale clear.
   */
  [[nodiscard]] bool keeps_stale_pixels() const {
    return effect.replaces_frame && !effect.persist_pixels;
  }

  /** @return Whether this driver owns the same latitude band for life. */
  [[nodiscard]] bool fixed_display_band() const { return effect.fixed_band; }

  /**
   * @brief Clears the entire current drawing buffer to black.
   */
  HS_FLASH_MEMBER void clear_buffer() {
    int c = effect.cur.load(std::memory_order_relaxed);
    std::fill_n(effect.bufs[c], effect.frame_width * effect.frame_height,
                Pixel(0, 0, 0));
  }

  /**
   * @brief Fills the current display clip, excluding its render margin.
   * @param color Fill color.
   */
  HS_FLASH_MEMBER void fill_display_clip(Pixel color) {
    const int c = effect.cur.load(std::memory_order_relaxed);
    const ClipRegion &clip = effect.clip_region;
    const int span = clip.x_end - clip.x_start;
    Pixel *const buffer = effect.bufs[c];

    if (span == effect.frame_width) {
      std::fill_n(buffer + clip.y_start * effect.frame_width,
                  span * (clip.y_end - clip.y_start), color);
      return;
    }

    for (int y = clip.y_start; y < clip.y_end; ++y) {
      std::fill_n(buffer + y * effect.frame_width + clip.x_start, span, color);
    }
  }

  /**
   * @brief Scales every pixel of the current display clip.
   * @param gain Channel multiplier in [0, 1].
   */
  HS_FLASH_MEMBER void scale_display_clip(float gain) {
    const uint16_t scale = frac_to_q16(gain);
    const int c = effect.cur.load(std::memory_order_relaxed);
    const ClipRegion &clip = effect.clip_region;
    Pixel *const buffer = effect.bufs[c];
    for (int y = clip.y_start; y < clip.y_end; ++y)
      for (int x = clip.x_start; x < clip.x_end; ++x) {
        Pixel &pixel = buffer[y * effect.frame_width + x];
        pixel = Pixel{}.lerp16(pixel, scale);
      }
  }

  /**
   * @brief Gets the width of the underlying effect.
   * @return The width in pixels.
   */
  [[nodiscard]] inline int width() const { return effect.width(); }
  /**
   * @brief Gets the height of the underlying effect.
   * @return The height in pixels.
   */
  [[nodiscard]] inline int height() const { return effect.height(); }
  /**
   * @brief Gets the effect's current clip region.
   * @return Const reference to the clip region (display + render margin).
   */
  [[nodiscard]] inline const ClipRegion &clip() const {
    return effect.clip_region;
  }

  /** @return Exact cached identity of this frame's clip. */
  [[nodiscard]] HS_HOT_INLINE inline ClipRegion::Key<> clip_key() const {
    return effect.render_clip_key;
  }

  /**
   * @brief Gets the frame's cached cylindrical x-clip predicate.
   * @return Const reference to the XClip the effect rebuilt on its last clip
   *         change; equals clip().x_clip().
   */
  [[nodiscard]] inline const ClipRegion::XClip &render_x_clip() const {
    return effect.render_x_clip;
  }

  /**
   * @brief Gets the window of the open TimeWindowScope.
   * @return The open window, or an inactive one admitting every column.
   */
  [[nodiscard]] inline const Spacetime::TimeWindow &time_window() const {
    return effect.time_window;
  }

  /**
   * @brief Tests a column against the frame's cached render clip.
   * @param x Column, in pixels.
   * @return True when @p x is inside the clip.
   */
  [[nodiscard]] inline bool clip_contains_x(int x) const {
    return !effect.render_x_clip.clipped(x);
  }

  /**
   * @brief Tests a row against the frame's cached render clip.
   * @param y Row, in pixels.
   * @return True when @p y is inside the clip.
   */
  [[nodiscard]] inline bool clip_contains_y(int y) const {
    return y >= effect.render_y_start && y < effect.render_y_end;
  }

  /**
   * @brief Checks if debug visuals are enabled.
   * @return True if debugging is active.
   */
  inline bool debug() const { return effect.debug_visuals; }

  /**
   * @brief Column-time state the frame's scans read.
   * @return The installed state, or null for fixed-meridian scans.
   */
  [[nodiscard]] const Scan::ColumnBasis *column_basis() const {
    return column_basis_state;
  }

  /**
   * @brief Installs the column-time state later scans of this frame read.
   * @param state State to install, or null; must outlive its installation.
   */
  void set_column_basis(const Scan::ColumnBasis *state) {
    column_basis_state = state;
  }

#if HS_ENABLE_TEST_HOOKS
  /**
   * @brief Test-only count of buffer_free() spin iterations across all Canvas
   *        ctors in this process.
   * @return The running spin-iteration count.
   */
  static unsigned long buffer_free_spin_count() {
    return s_buffer_free_spins.load(std::memory_order_relaxed);
  }
#endif

private:
  /**
   * @brief Spins until the effect has a free back buffer.
   * @details Only the main loop writes cur/next; the ISR only sets
   * prev = next. Traps via the watchdog if the display ISR stalls.
   */
  void wait_for_free_buffer() {
    HS_PROFILE(canvas_buffer_wait);
    HS_PC_SAMPLE_PAUSE();
    if (effect.buffer_free())
      return;
#if HS_ENABLE_TEST_HOOKS
    const unsigned long WATCHDOG_US = buffer_free_watchdog_us();
#else
    constexpr unsigned long WATCHDOG_US = BUFFER_FREE_WATCHDOG_US;
#endif
    const uint32_t wait_start = static_cast<uint32_t>(micros());
    while (!effect.buffer_free()) {
      // no death case: requires a display stall past the test watchdog bound.
      HS_CHECK(static_cast<uint32_t>(micros()) - wait_start < WATCHDOG_US,
               "buffer_free watchdog timeout — display ISR stalled");
#if HS_ENABLE_TEST_HOOKS
      s_buffer_free_spins.fetch_add(1, std::memory_order_relaxed);
#endif
    }
  }

  /**
   * @brief Clears whatever of the freshly acquired buffer can still show stale
   *        pixels from the frame that last wrote it.
   * @details Clears only the display band unless the effect reads outside it.
   *          Render-margin pixels are never displayed.
   */
  void clear_stale_pixels() {
#if HS_ENABLE_TEST_HOOKS
    if (effect.force_full_buffer_clear) {
      clear_buffer();
      return;
    }
#endif
    if (effect.reads_outside_band)
      clear_buffer();
    else
      clear_display_clip_buffer();
  }

  /**
   * @brief Clears the current display clip, excluding its render margin.
   */
  HS_FLASH_MEMBER void clear_display_clip_buffer() {
    fill_display_clip(Pixel(0, 0, 0));
  }

  /** Watchdog bound for the ctor buffer_free() spin (µs). */
  static constexpr unsigned long BUFFER_FREE_WATCHDOG_US = 2000000UL;

#if HS_ENABLE_TEST_HOOKS
  /**
   * @brief Test-only watchdog bound, overridable via HS_BUFFER_FREE_WATCHDOG_US.
   * @return The bound in µs; BUFFER_FREE_WATCHDOG_US unless the environment
   *         supplies a positive override.
   * @details Read once per process.
   */
  static unsigned long buffer_free_watchdog_us() {
    static const unsigned long resolved = [] {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
      const char *e = std::getenv("HS_BUFFER_FREE_WATCHDOG_US");
#pragma clang diagnostic pop
      const unsigned long value = hs_test::parse_buffer_watchdog_us(e);
      return value ? value : BUFFER_FREE_WATCHDOG_US;
    }();
    return resolved;
  }
#endif

  friend class TimeWindowScope;

  Effect &effect; /**< Reference to the owning Effect instance. */
  /// Column-time state installed for this frame's scans; null for none.
  const Scan::ColumnBasis *column_basis_state = nullptr;
#if HS_ENABLE_TEST_HOOKS
  inline static std::atomic<unsigned long> s_buffer_free_spins{0};
#endif
};

/**
 * @brief Scoped render-x window: restricts the column loops that honour it to
 *        one run of half-turn columns on both arms, or on one, inside the
 *        driver clip.
 * @details Leaves the clip and its culls untouched; only windowed walks such as
 * `Scan::Shader::walk_grid` skip the columns outside it. Windows do not nest.
 */
class TimeWindowScope {
public:
  /**
   * @brief Opens the window on a drawing canvas.
   * @param canvas Canvas whose frame is being drawn.
   * @param begin First half-turn column.
   * @param end One past the last half-turn column, at most half the width.
   * @param arm The one arm admitted, 0 or 1, or -1 for both.
   */
  HS_FLASH_MEMBER TimeWindowScope(Canvas &canvas, int begin, int end,
                                  int arm = -1)
      : effect(canvas.effect) {
    HS_CHECK(!effect.time_window.active, "render-x windows do not nest");
    HS_CHECK(begin >= 0 && begin <= end && end <= effect.frame_width / 2,
             "render-x window must lie within the half-turn");
    HS_CHECK(arm >= -1 && arm <= 1, "render-x window arm must be -1, 0 or 1");
    const int shift = arm < 0 ? 0 : (2 * arm - 1) * (effect.frame_width / 2);
    effect.time_window = {begin + shift, end + shift, true};
  }

  /** @brief Closes the window, admitting every column again. */
  ~TimeWindowScope() { effect.time_window = {}; }

  TimeWindowScope(const TimeWindowScope &) = delete;
  TimeWindowScope &operator=(const TimeWindowScope &) = delete;

private:
  Effect &effect; /**< Effect whose frame the window restricts. */
};
