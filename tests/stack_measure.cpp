/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Host stack high-water-mark gate across every effect: fails (non-zero exit)
 * if the worst effect exceeds the device's DTCM stack reservation.
 *
 * Method: stack painting. Paint free stack below SP with an address-keyed
 * pattern, run the smoke frames and long preset handoffs, then find the deepest
 * window damaged past the paint-gap noise floor, which the deepest
 * CONTROL_BYTES of the region calibrate. Host log formatting is replaced by
 * a stand-in for the device's log line.
 */
#include <algorithm>
#include <array>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <new>
#include <variant>

#include "targets/effects.h"
#include "core/memory.h"
#include "tests/test_fixture.h"

static_assert(hs_test::PRODUCTION_RENDER_CAPABILITIES,
              "stack_measure must measure production render capabilities");

namespace {

constexpr int W = CANVAS_W; // Phantasm device canvas
constexpr int H = CANVAS_H;
const int FRAMES = hs_test::smoke_frames();
constexpr int CHUNK = 2048;
constexpr size_t WIN = 256; // classifier granularity

// Deepest slice of the painted region, taken as untouched.
constexpr size_t CONTROL_BYTES = 65536;

#ifndef HS_DEVICE_STACK_FLOOR_BYTES
#error "HS_DEVICE_STACK_FLOOR_BYTES comes from tests/contract_checks.cmake"
#endif

// The device's DTCM stack reservation
// (phantasm.regions.ram1.free_min_bytes in tools/teensy_budgets.json).
constexpr size_t BUDGET_BYTES = HS_DEVICE_STACK_FLOOR_BYTES;

uintptr_t g_lo;
static_assert(HS_EFFECT_COUNT > 0);
int g_unmeasured = 0;
int g_overran = 0;

// Paint value for a byte, keyed to its address so an incidental workload byte
// matches only ~1/256 of the time.
inline uint8_t paint_byte(uintptr_t x) {
  return static_cast<uint8_t>((x ^ (x >> 7)) * 0x2Bu + 0xA5u);
}

// Native stack inspection below SP, outside C++ object lifetimes.
inline uint8_t stack_byte(uintptr_t address) {
#if defined(__x86_64__)
  uint8_t value;
  asm volatile("movb (%1), %0" : "=q"(value) : "r"(address) : "memory");
  return value;
#elif defined(__aarch64__)
  unsigned value;
  asm volatile("ldrb %w0, [%1]" : "=r"(value) : "r"(address) : "memory");
  return static_cast<uint8_t>(value);
#else
#error "stack_measure requires a native stack-byte reader for this architecture"
#endif
}

// Bytes of a WIN-sized window that no longer hold their paint value.
inline size_t mismatch(uintptr_t p) {
  size_t m = 0;
  for (size_t i = 0; i < WIN; ++i)
    if (stack_byte(p + i) != paint_byte(p + i))
      ++m;
  return m;
}

// Descend painting the address-keyed pattern, then unwind. After return the
// painted region starts at g_lo and sits below the caller's SP (free stack).
__attribute__((noinline)) void paint(int chunks) {
  volatile uint8_t buf[CHUNK];
  for (int i = 0; i < CHUNK; ++i)
    buf[i] = paint_byte(reinterpret_cast<uintptr_t>(&buf[i]));
  const uintptr_t lo = reinterpret_cast<uintptr_t>(buf);
  if (!g_lo || lo < g_lo)
    g_lo = lo;
  if (chunks > 1)
    paint(chunks - 1);
  asm volatile("" ::"r"(lo)
               : "memory"); // defeat tail-call / dead-store elision
}

template <typename EffectT>
__attribute__((noinline)) EffectT *construct_effect() {
  EffectT *concrete = new (std::nothrow) EffectT();
  HS_CHECK(concrete != nullptr, "stack probe effect allocation failed");
  concrete->init();
  return concrete;
}

// Stands in for the device hs::log line buffer; host libc formatting does not
// run on the device.
void device_log_line(const char *, va_list) {
  volatile char line[256];
  line[0] = 0;
  line[sizeof(line) - 1] = 0;
}

template <typename EffectT> struct DepartingEffect : EffectT {
  static constexpr bool CHOREOGRAPHED =
      requires { EffectT::preset_departure(size_t{0}); };

  void draw(int frame) {
    hs_test::pin_frame_clock(frame);
    this->draw_frame();
    this->advance_display();
  }

  void depart(size_t index, int frame) {
    HS_CHECK(this->change_preset(index,
                                 PresetHost::PresetChangeOrigin::SYNCHRONIZED),
             "stack probe preset selection failed: %zu", index);
    if constexpr (CHOREOGRAPHED)
      this->hold_initial_preset(0);
    draw(frame);
    if constexpr (CHOREOGRAPHED) {
      using Base = typename EffectT::ChoreographedEffect;
      if (Segue::Preset::frames(EffectT::preset_departure(index)) > 0)
        HS_CHECK(this->Base::transition.active &&
                     this->Base::transition.from_index == index,
                 "stack probe missed departure from preset %zu", index);
    }
  }

  void measure_handoffs(int dwell) {
    if constexpr (CHOREOGRAPHED) {
      using Base = typename EffectT::ChoreographedEffect;
      using namespace Segue::Preset;
      std::array<bool, std::variant_size_v<Departure>> measured{};
      int frame = FRAMES;
      for (size_t index = 0; index < this->getPresetCount(); ++index) {
        const auto departure = EffectT::preset_departure(index);
        const int duration = frames(departure);
        if (duration <= dwell || measured[departure.index()] ||
            !(polar(departure) || std::holds_alternative<Fade>(departure) ||
              std::holds_alternative<Collapse>(departure)))
          continue;
        measured[departure.index()] = true;
        depart(index, frame++);
        for (int step = 0; step < duration && this->Base::transition.active;
             ++step)
          draw(frame++);
        HS_CHECK(!this->Base::transition.active &&
                     this->Base::transition.adopted,
                 "stack probe missed handoff from preset %zu", index);
      }
    }
  }
};

template <typename EffectT> __attribute__((noinline)) void run_effect() {
  hs_test::reset_globals();
  hs_test::pin_frame_clock(0);
  auto *effect = construct_effect<DepartingEffect<EffectT>>();
  const int presets = static_cast<int>(effect->getPresetCount());
  const int opening = presets > 1 ? FRAMES / 2 : FRAMES;
  const int dwell =
      presets > 1 ? std::max(1, (FRAMES - opening) / (presets - 1)) : FRAMES;
  for (int f = 0; f < FRAMES; ++f) {
    if (f >= opening && (f - opening) % dwell == 0) {
      const size_t index = 1 + (f - opening) / dwell % (presets - 1);
      effect->depart(index, f);
    } else {
      effect->draw(f);
    }
  }
  if (presets > 1)
    effect->measure_handoffs(dwell);
  volatile auto px = effect->get_pixel(0, 0); // keep the render live
  (void)px;
  delete effect;
}

constexpr size_t PROBE_BYTES = 16384;

__attribute__((noinline)) void depth_probe() {
  volatile uint8_t buf[PROBE_BYTES];
  for (size_t i = 0; i < PROBE_BYTES; ++i)
    buf[i] = 0;
  asm volatile("" : : "r"(buf) : "memory");
}

template <void (*Run)()> size_t measure(const char *name) {
  g_lo = 0;
  paint(220);
  volatile uint8_t topmark;
  const uintptr_t top = reinterpret_cast<uintptr_t>(&topmark);
  Run();
  const uintptr_t lo = g_lo;
  // Worst untouched window in the control band = the paint-gap noise floor.
  size_t floor_mismatch = 0;
  for (uintptr_t p = lo; p + WIN <= lo + CONTROL_BYTES && p + WIN < top;
       p += WIN) {
    size_t m = mismatch(p);
    if (m > floor_mismatch)
      floor_mismatch = m;
  }
  size_t peak = 0;
  if (floor_mismatch >= WIN / 4) {
    ++g_overran;
    std::printf("  %-22s control band dirty (%zu/%zu B) — reach ran past the "
                "painted region\n",
                name, floor_mismatch, WIN);
  } else {
    // Deepest window damaged past the floor.
    for (uintptr_t p = lo; p + WIN < top; p += WIN)
      if (mismatch(p) > floor_mismatch) {
        peak = static_cast<size_t>(top - p);
        break;
      }
    std::printf("  %-22s peak = %6zu B\n", name, peak);
  }
  if (peak == 0 && floor_mismatch < WIN / 4)
    ++g_unmeasured;
  return peak;
}

} // namespace

int main() {
  if (!hs_test::require_ci_smoke_frames())
    return 1;
  hs::host_log_sink = device_log_line;
  std::printf("=== host stack high-water mark per effect (-Os, %dx%d, "
              "%d frames plus long handoffs) ===\n",
              W, H, FRAMES);
  const size_t probe = measure<depth_probe>("stack depth probe");
  if (probe < PROBE_BYTES - WIN || probe > PROBE_BYTES + CHUNK) {
    std::printf("stack probe missed expected depth %zu B\n", PROBE_BYTES);
    return 1;
  }
  size_t worst = 0;
  const char *worst_name = "";
#define HS_MEASURE_ONE(name)                                                   \
  {                                                                            \
    size_t p = measure<run_effect<name<W, H>>>(#name);                         \
    if (p > worst) {                                                           \
      worst = p;                                                               \
      worst_name = #name;                                                      \
    }                                                                          \
  }
  HS_EFFECT_LIST(HS_MEASURE_ONE)
#undef HS_MEASURE_ONE
  if (g_overran != 0) {
    std::printf("%d effect(s) exceeded the painted stack region\n", g_overran);
    return 1;
  }
  if (g_unmeasured != 0) {
    std::printf("%d effect(s) reported peak = 0 B — the paint-density probe "
                "found no written window, so the budget below scores nothing\n",
                g_unmeasured);
    return 1;
  }
  const bool over = worst > BUDGET_BYTES;
  std::printf("\nWORST: %s = %zu B (%.1f KB)   device floor %zu B   [%s]\n",
              worst_name, worst, worst / 1024.0, BUDGET_BYTES,
              over ? "FAIL" : "PASS");
  if (over)
    std::printf("  stack budget exceeded — a deep call chain grew; see "
                "tests/stack_measure.cpp header.\n");
  return over ? 1 : 0;
}
