/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#ifndef HS_ANIMATION_INTERNAL
#error internal fragment of animation.h; include "animation.h" instead
#endif

/**
 * @file trails.h
 * @brief Trail histories, the TrailBody aggregate, the TrailAge progress
 * transform and the tween, deep_tween_frames and deep_tween traversals.
 */

namespace Animation {

/** @brief Number of retained trail motion snapshots. */
inline constexpr int TRAIL_HISTORY_LENGTH = 115;
/// Orientation sub-frame capacity for trail motion.
inline constexpr int TRAIL_ORIENTATION_SUBSTEPS = 16;

/**
 * @brief Fixed-capacity history of snapshots over a StaticCircularBuffer.
 * @tparam T The snapshot type stored in the trail.
 * @tparam CAP The maximum number of snapshots to keep.
 */
template <typename T, int CAP> class Trail {
public:
  static constexpr int CAPACITY = CAP; /**< Max retained snapshots. */

  /**
   * @brief Records a snapshot.
   * @param source The value to copy into the trail.
   */
  void record(const T &source) { snapshots.push_back(source); }

  /**
   * @brief Gets the number of recorded snapshots.
   * @return Count of live snapshots in the trail.
   */
  size_t length() const { return snapshots.size(); }

  /**
   * @brief Gets a specific snapshot.
   * @param i Index into the history: 0 is the OLDEST snapshot, length()-1 the
   *          newest.
   * @return Const reference to the requested snapshot.
   */
  const T &get(size_t i) const { return snapshots[i]; }

  /**
   * @brief Gets a specific snapshot (mutable). 0 is oldest, length()-1 newest.
   * @param i Index into the history (0 oldest, length()-1 newest).
   * @return Mutable reference to the requested snapshot.
   */
  T &get(size_t i) { return snapshots[i]; }

  /**
   * @brief Visits every snapshot oldest-to-newest.
   * @param fn Invoked as `void(const T &, uint32_t i)`, i being the same index
   *        get() takes.
   */
  template <typename F> void for_each(F &&fn) const {
    snapshots.for_each(std::forward<F>(fn));
  }

  /**
   * @brief Visits every snapshot oldest-to-newest with its normalized age.
   * @param fn Invoked as `void(const T &, float t)`, t running from 0 at the
   *        oldest snapshot to 1 at the newest; a lone snapshot reads 1.
   */
  template <typename F>
  __attribute__((always_inline)) void for_each_aged(F &&fn) const {
    const size_t len = snapshots.size();
    if (len == 0)
      return;
    if (len == 1) {
      fn(snapshots[0], 1.0f);
      return;
    }
    const float denominator = static_cast<float>(len - 1);
    snapshots.for_each([&](const T &snapshot, uint32_t i) {
      fn(snapshot, static_cast<float>(i) / denominator);
    });
  }

  /**
   * @brief Clears the history.
   */
  void clear() { snapshots.clear(); }

  /**
   * @brief Removes the oldest snapshot.
   */
  void expire() { snapshots.pop_front(); }

private:
  StaticCircularBuffer<T, CAP> snapshots;
};

/** @brief History of Orientation states. */
template <typename OrientationType, int CAP>
using OrientationTrail = Trail<OrientationType, CAP>;

/** @brief History of world-space Vector positions. */
template <int CAP> using VectorTrail = Trail<math::Vector, CAP>;

/**
 * @brief One animated body: world orientation, its recorded trail, and the
 *        local direction vector drawn from it.
 * @tparam CAP Orientations retained in the trail.
 * @tparam SUBSTEPS Interpolation slots per Orientation, shared by the recorded
 *         trail and Motion.
 */
template <int CAP, int SUBSTEPS> struct TrailBody {
  math::Orientation<SUBSTEPS> orientation; /**< Current world orientation. */
  OrientationTrail<math::Orientation<SUBSTEPS>, CAP>
      trail;      /**< Recorded past orientations. */
  math::Vector v; /**< Local direction vector drawn as the body axis. */

  /** @brief Constructs a body with its direction vector on the Y axis. */
  TrailBody() : v(math::Y_AXIS) {}
};

/**
 * @brief Fixed-capacity history of unit-sphere positions, quantized to snorm16.
 * @tparam CAP The maximum number of snapshots to keep.
 * @details Components are clamped to [-1, 1] on record; get() decodes and
 * returns by value.
 */
template <int CAP> class QuantizedVectorTrail {
public:
  static constexpr int CAPACITY = CAP; /**< Max retained snapshots. */

  /**
   * @brief Records a snapshot, quantizing each component.
   * @param source The position to copy into the trail; components outside
   *        [-1, 1] are clamped.
   */
  void record(const math::Vector &source) {
    snapshots.record(math::Snorm3::encode(source));
  }

  /**
   * @brief Gets the number of recorded snapshots.
   * @return Count of live snapshots in the trail.
   */
  size_t length() const { return snapshots.length(); }

  /**
   * @brief Decodes a specific snapshot.
   * @param i Index into the history: 0 is the OLDEST snapshot, length()-1 the
   *          newest (same ordering as Trail).
   * @return The decoded position, by value.
   */
  math::Vector get(size_t i) const { return snapshots.get(i).decode(); }

  /**
   * @brief Visits decoded snapshots with normalized oldest-to-newest progress.
   * @param callback Invoked as `void(const Vector &, float t)`.
   */
  HS_NOINLINE_NOCLONE void tween(VectorTweenRef callback) const {
    snapshots.for_each_aged(
        [&](const math::Snorm3 &s, float t) { callback(s.decode(), t); });
  }

  /**
   * @brief Clears the history.
   */
  void clear() { snapshots.clear(); }

  /**
   * @brief Removes the oldest snapshot.
   */
  void expire() { snapshots.expire(); }

private:
  Trail<math::Snorm3, CAP> snapshots;
};

/** @brief Maps trail progress back across a recording step. */
struct TrailAge {
  float spans;  ///< Contributing age intervals, positive after eviction.
  bool evicted; ///< Whether recording evicted the tail.

  /** @brief Precomputed progress transform for a trail. */
  struct Transform {
    float scale; ///< Progress multiplier.
    float shift; ///< Eviction offset.
  };

  /** @brief Precomputes the frame-start progress transform.
   * @return Scale and shift before clamping at the previous head. */
  HS_HOT_INLINE Transform start() const { return {scaled(1.0f), shift()}; }

  /** @brief Maps progress to the frame start before clamping.
   * @param progress Frame-end progress.
   * @return Progress scaled before division, offset for eviction. */
  HS_HOT_INLINE float start(float progress) const {
    return scaled(progress) + shift();
  }

  /** @brief Precomputes the change in progress for interpolation.
   * @return Scale and shift for the unclamped change from frame end to start. */
  HS_HOT_INLINE Transform delta() const {
    return {filling() ? 1.0f / (spans - 1.0f) : 0.0f, shift()};
  }

private:
  HS_HOT_INLINE float scaled(float progress) const {
    return filling() ? progress * spans / (spans - 1.0f) : progress;
  }
  HS_HOT_INLINE bool filling() const { return !evicted && spans > 1.0f; }
  HS_HOT_INLINE float shift() const { return evicted ? 1.0f / spans : 0.0f; }
};

} // namespace Animation

/**
 * @brief Helper to iterate over an Orientation's historical frames.
 * @tparam CAP Orientation sub-frame capacity.
 * @param o The orientation to iterate.
 * @param callback The function to call for each frame: `void(const Quaternion&,
 * float t)`, with t in (0, 1] — index 0 is skipped, so a multi-step history
 * never emits t = 0.
 */
template <int CAP>
void tween(const math::Orientation<CAP> &o, TweenRef callback) {
  int len = o.length();
  // Index 0 repeats the previous frame's end pose; a lone snapshot still draws.
  int start = (len > 1) ? 1 : 0;
  for (int i = start; i < len; ++i) {
    // A lone snapshot is the newest sub-position → t = 1 (age-neutral).
    float t = (len > 1) ? static_cast<float>(i) / (len - 1) : 1.0f;
    callback(o.get(i), t);
  }
}

/**
 * @brief Helper to iterate over a VectorTrail's historical frames.
 * @tparam CAP Trail capacity.
 * @param trail The trail to iterate.
 * @param callback The function to call for each frame: `void(const Vector&,
 * float t)`.
 */
template <int CAP>
void tween(const Animation::VectorTrail<CAP> &trail, VectorTweenRef callback) {
  trail.for_each_aged(callback);
}

/**
 * @brief Helper to iterate over a QuantizedVectorTrail's historical frames.
 * @tparam CAP Trail capacity.
 * @param trail The trail to iterate.
 * @param callback The function to call for each frame: `void(const Vector&,
 * float t)`. Forwards to the member tween.
 */
template <int CAP>
void tween(const Animation::QuantizedVectorTrail<CAP> &trail,
           VectorTweenRef callback) {
  trail.tween(callback);
}

/**
 * @brief deep_tween grouped by trail frame: one callback per contributing
 * frame with that frame's sub-positions and global t values.
 * @param trail The OrientationTrail to iterate.
 * @param callback Invoked per contributing frame as `void(const Quaternion
 * *qs, const float *ts, int count)` or the same arguments prefixed by
 * `(size_t record_index, size_t sub_index)`. Concatenated over frames, (qs, ts) is
 * exactly deep_tween's emission order. qs points into the frame's own
 * storage; ts into a buffer reused across callbacks — neither outlives the
 * call.
 */
template <typename FrameFn>
HS_HOT_FLASH_MEMBER void deep_tween_frames(const Tweenable auto &trail,
                                           FrameFn &&callback) {
  using FrameT = std::remove_cvref_t<decltype(trail.get(0))>;
  float ts[FrameT::CAPACITY];
  auto emit = [&](size_t record, size_t sub, const math::Quaternion *qs,
                  const float *times, int count) {
    if constexpr (requires { callback(record, sub, qs, times, count); })
      callback(record, sub, qs, times, count);
    else
      callback(qs, times, count);
  };

  size_t trail_len = trail.length();
  if (trail_len == 0)
    return;

  // End the age ramp at 1.0 on the newest frame that contributes.
  size_t last = trail_len - 1;
  while (last > 0 && trail.get(last).length() <= 1)
    --last;

  // A motionless trail's lone sub-position reads t = 1 so a static head shows.
  if (last == 0 && trail.get(0).length() == 1) {
    ts[0] = 1.0f;
    const size_t head = trail_len - 1;
    emit(head, 0, &trail.get(head).get(0), ts, 1);
    return;
  }

  // Interior length-1 frames emit nothing; span only the contributing frames.
  size_t num_active = 0;
  for (size_t i = 0; i <= last; ++i)
    if (i == 0 || trail.get(i).length() > 1)
      ++num_active;
  float span = static_cast<float>(num_active);

  size_t active_idx = 0;
  for (size_t i = 0; i <= last; ++i) {
    const auto &frame = trail.get(i);
    int frame_size = frame.length();
    if (i != 0 && frame_size <= 1)
      continue;
    int start_j = (i == 0) ? 0 : 1;

    int count = 0;
    for (int j = start_j; j < frame_size; ++j) {
      float sub_t =
          (frame_size > 1) ? static_cast<float>(j) / (frame_size - 1) : 1.0f;
      ts[count++] = (static_cast<float>(active_idx) + sub_t) / span;
    }
    // Sub-positions are contiguous in the frame's storage, so one pointer
    // spans [start_j, frame_size).
    emit(i, start_j, &frame.get(start_j), ts, count);
    ++active_idx;
  }
}

/**
 * @brief Helper to iterate over an Animation::OrientationTrail, flattening its
 * per-frame sub-positions. A bare Orientation has no per-frame structure to
 * flatten — use tween() for that.
 * @param trail The OrientationTrail to iterate.
 * @param callback Callable (const Quaternion&, float t), optionally prefixed
 *        by (size_t record_index, size_t sub_index).
 */
void deep_tween(const Tweenable auto &trail, auto &&callback) {
  deep_tween_frames(trail, [&](size_t record, size_t sub,
                               const math::Quaternion *qs, const float *ts,
                               int count) {
    for (int i = 0; i < count; ++i) {
      if constexpr (requires { callback(record, sub + i, qs[i], ts[i]); })
        callback(record, sub + i, qs[i], ts[i]);
      else
        callback(qs[i], ts[i]);
    }
  });
}
