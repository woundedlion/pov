/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
// Counts operator new calls during effect construction, initialization, preset
// changes, and rendering.
#include "targets/effects.h"
#include "tests/departing_effect.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <new>
#include <variant>

namespace {

bool g_counting = false;
int g_allocations = 0;

void *allocate(std::size_t size) {
  if (g_counting)
    ++g_allocations;
  if (void *p = std::malloc(size ? size : 1))
    return p;
  std::fputs("frame_heap_check: out of memory\n", stderr);
  std::abort();
}

void *allocate_aligned(std::size_t size, std::align_val_t alignment) {
  if (g_counting)
    ++g_allocations;
  const auto align =
      std::max(static_cast<std::size_t>(alignment), sizeof(void *));
  const auto bytes = std::max(size, std::size_t{1});
#ifdef _WIN32
  void *p = _aligned_malloc(bytes, align);
#else
  void *p = std::aligned_alloc(align, (bytes + align - 1) / align * align);
#endif
  if (p)
    return p;
  std::fputs("frame_heap_check: out of memory\n", stderr);
  std::abort();
}

void release_aligned(void *p) {
#ifdef _WIN32
  _aligned_free(p);
#else
  std::free(p);
#endif
}

/** @brief Counts allocations for the lifetime of the scope. */
struct CountAllocations {
  CountAllocations() {
    g_allocations = 0;
    g_counting = true;
  }
  ~CountAllocations() { g_counting = false; }
};

/** @brief Frames drawn after each preset change. */
constexpr int FRAMES_PER_PRESET = 3;

template <template <int, int> class E, int W = hs_test::effects_tests::SMALL_W,
          int H = hs_test::effects_tests::SMALL_H>
void draw_without_heap(const char *name) {
  HS_CONTEXT(name);
  HS_CONTEXT("width", W);
  hs_test::reset_globals();
  hs_test::pin_frame_clock(0);
  using Probe = hs_test::DepartingEffect<E<W, H>>;
  std::unique_ptr<Probe> effect;
  {
    CountAllocations count;
    effect = std::make_unique<Probe>();
    effect->init();
    HS_EXPECT_EQ(g_allocations, 1);
  }
  int allocations = 0;
  int frames = 0;
  const auto draw = [&](int count) {
    for (const int end = frames + count; frames < end; ++frames) {
      hs_test::pin_frame_clock(frames);
      CountAllocations counting;
      effect->draw_frame();
      effect->advance_display();
      allocations += g_allocations;
    }
  };
  draw(hs_test::smoke_frames());
  Effect &host = *effect;
  for (size_t preset = 1; preset < host.getPresetCount(); ++preset) {
    HS_CONTEXT("preset", static_cast<long long>(preset));
    bool selected = false;
    {
      CountAllocations count;
      selected = host.synchronizePreset(preset);
      allocations += g_allocations;
    }
    HS_EXPECT_TRUE(selected);
    draw(FRAMES_PER_PRESET);
  }
  if constexpr (W == hs_test::effects_tests::SMALL_W &&
                H == hs_test::effects_tests::SMALL_H) {
    CountAllocations count;
    frames = effect->measure_handoffs(
        frames, [](const Segue::Preset::Departure &departure, int duration) {
          return std::holds_alternative<Segue::Preset::Lerp>(departure)
                     ? std::min(duration, FRAMES_PER_PRESET)
                     : duration;
        });
    allocations += g_allocations;
  }
  if (allocations != 0)
    std::printf("  HEAP %-20s %d allocation(s) over %d frames @ %dx%d\n", name,
                allocations, frames, W, H);
  HS_EXPECT_EQ(allocations, 0);
}

} // namespace

void *operator new(std::size_t size) { return allocate(size); }
void *operator new[](std::size_t size) { return allocate(size); }
void *operator new(std::size_t size, const std::nothrow_t &) noexcept {
  return allocate(size);
}
void *operator new[](std::size_t size, const std::nothrow_t &) noexcept {
  return allocate(size);
}
void *operator new(std::size_t size, std::align_val_t alignment) {
  return allocate_aligned(size, alignment);
}
void *operator new[](std::size_t size, std::align_val_t alignment) {
  return allocate_aligned(size, alignment);
}
void *operator new(std::size_t size, std::align_val_t alignment,
                   const std::nothrow_t &) noexcept {
  return allocate_aligned(size, alignment);
}
void *operator new[](std::size_t size, std::align_val_t alignment,
                     const std::nothrow_t &) noexcept {
  return allocate_aligned(size, alignment);
}
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }
void operator delete[](void *p, std::size_t) noexcept { std::free(p); }
void operator delete(void *p, const std::nothrow_t &) noexcept { std::free(p); }
void operator delete[](void *p, const std::nothrow_t &) noexcept {
  std::free(p);
}
void operator delete(void *p, std::align_val_t) noexcept { release_aligned(p); }
void operator delete[](void *p, std::align_val_t) noexcept {
  release_aligned(p);
}
void operator delete(void *p, std::size_t, std::align_val_t) noexcept {
  release_aligned(p);
}
void operator delete[](void *p, std::size_t, std::align_val_t) noexcept {
  release_aligned(p);
}
void operator delete(void *p, std::align_val_t,
                     const std::nothrow_t &) noexcept {
  release_aligned(p);
}
void operator delete[](void *p, std::align_val_t,
                       const std::nothrow_t &) noexcept {
  release_aligned(p);
}

int main() {
  if (!hs_test::require_ci_smoke_frames())
    return 1;
  hs_test::ModuleFixture fixture("frame_heap (no extra effect allocations)");
  {
    CountAllocations count;
    void *probe = ::operator new(1);
    ::operator delete(probe);
    constexpr auto SMALL_ALIGN = static_cast<std::align_val_t>(1);
    void *aligned_probe = ::operator new(0, SMALL_ALIGN);
    ::operator delete(aligned_probe, SMALL_ALIGN);
    HS_EXPECT_EQ(g_allocations, 2);
  }
#define HS_DRAW_WITHOUT_HEAP(name) draw_without_heap<name>(#name);
  HS_EFFECT_LIST(HS_DRAW_WITHOUT_HEAP)
#undef HS_DRAW_WITHOUT_HEAP
  if (hs_test::effects_full_suite()) {
#define HS_DRAW_FULL_WITHOUT_HEAP(name)                                        \
  draw_without_heap<name, CANVAS_W, CANVAS_H>(#name);
    HS_EFFECT_LIST(HS_DRAW_FULL_WITHOUT_HEAP)
#undef HS_DRAW_FULL_WITHOUT_HEAP
  } else {
    draw_without_heap<ShapeShifter, CANVAS_W, CANVAS_H>("ShapeShifter");
  }
  return fixture.result() ? 1 : 0;
}
