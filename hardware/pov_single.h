/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file pov_single.h
 * @brief Single-Teensy POV display driver for the Holosphere.
 *
 * One Teensy controls one LED strip spanning both sides of the ring.
 * The IntervalTimer ISR sweeps columns at a rate derived from RPM and
 * the virtual canvas width.
 */
#pragma once
#include "core/platform/led.h" // PIN_DATA, PIN_CLOCK (FastLED path)
#include "core/platform/effect_identity.h"
#include "hardware/pov_single_map.h"
#include "hardware/device_effect.h"

#ifdef ARDUINO
#include <Arduino.h>
#ifdef USE_DMA_LEDS
#include "hardware/dma_led.h"
#else
#include <FastLED.h>
#endif
#include "core/render/canvas.h"
#include <utility>

/**
 * @brief Manages the display loop for a single-Teensy POV rig.
 * @tparam S Total LED count on the strip (both sides of the ring).
 * @tparam RPM The rotations per minute of the device.
 */
template <int S, int RPM> class POVDisplay {
  static_assert(S > 0 && S % 2 == 0,
                "POVDisplay requires an even, positive LED count S");

public:
  POVDisplay() = delete;
  /** Initializes the transport after Arduino core startup; call once. */
  static void begin() {
#ifdef USE_DMA_LEDS
    led_controller.begin();
    led_controller.apply_default_calibration();
#else
    FastLED.addLeds<WS2801, PIN_DATA, PIN_CLOCK, RGB,
                    DATA_RATE_MHZ(pov::FASTLED_CLOCK_MHZ)>(leds, S);
    restore_correction_baseline();
    FastLED.setBrightness(255);
#endif
    hs::set_panic_park_hook([] {
      timer.end();
#ifdef USE_DMA_LEDS
      led_controller.park_black();
#else
      FastLED.showColor(CRGB::Black);
#endif
    });
  }

  /**
   * @brief Runs a specific Effect for a given duration.
   * @tparam E The Effect class to run.
   * @tparam Args Effect constructor argument types.
   * @param duration The time in seconds to run the effect.
   * @param args Arguments forwarded to the effect constructor.
   * @details Fills E's scanline LUTs before construction, so the first frame
   * does not pay the lazy fill.
   */
  template <typename E, typename... Args>
  static void show(unsigned long duration, Args &&...args) {
    hs::seed_effect_stream<E>();
    E *e = construct_device_effect<E>(std::forward<Args>(args)...);
    run(e, duration);
    delete e;
  }

private:
#if defined(USE_DMA_LEDS)
  /**
   * @brief HD107S SPI clock for the single-board DMA path, in Hz.
   */
  static constexpr uint32_t SPI_CLOCK_HZ =
      DMALEDController<S>::DEFAULT_CLOCK_HZ;

#else
  // FastLED's WS2801Controller waits up to 1000 us before each transmission.
  static constexpr unsigned long FASTLED_SHOW_US =
      pov::fastled_show_us(S, pov::FASTLED_CLOCK_MHZ);
#endif

  /**
   * @brief Non-template core of show(): drives the column ISR for the effect's
   * lifetime.
   * @param e Effect to run; borrowed, not owned.
   * @param duration The time in seconds to run the effect.
   * @details Publishes e to the ISR only while the timer is attached.
   */
  static void run(Effect *e, unsigned long duration) {
    // Unsigned (millis() - start) stays correct across the millis() wrap.
    const unsigned long start = millis();
    HS_CHECK(
        duration <= ~0UL / 1000UL,
        "show duration too long (duration*1000 ms overflows unsigned long)");
    const unsigned long duration_ms = duration * 1000;
    HS_CHECK(effect == nullptr,
             "POVDisplay::run() re-entered while an effect is live");
    effect = e;
    HS_CHECK(effect->height() == S / 2,
             "POVDisplay: effect canvas height must equal S/2");
    // Odd width truncates w/2, misregistering the bottom hemisphere.
    HS_CHECK(effect->width() % 2 == 0,
             "POVDisplay: effect canvas width must be even");
    x = 0;
    static_assert(RPM > 0, "POVDisplay: RPM must be positive");
    const unsigned long cols_per_min =
        static_cast<unsigned long>(RPM) * effect->width();
    HS_CHECK(cols_per_min > 0, "column sweep rate is zero (width is 0)");
    const float interval_us = pov::column_interval_us(cols_per_min);
    HS_CHECK(interval_us >= 1,
             "column interval below 1 µs (RPM/width too high)");
#if defined(USE_DMA_LEDS)
    const auto transfer_bytes = dma::transfer_len(
        HD107SFrame<S>::BUFFER_SIZE, HD107SFrame<S>::COMPOSITE_SIZE,
        effect->strobe_columns());
    // no death case: Arduino-only display startup.
    HS_CHECK(interval_us > dma::transfer_us(transfer_bytes, SPI_CLOCK_HZ),
             "LED transfer outlasts the column period (S, RPM and canvas width "
             "would overrun the DMA every column)");
#else
    HS_CHECK(interval_us >
                 FASTLED_SHOW_US * (effect->strobe_columns() ? 2UL : 1UL),
             "FastLED transfer outlasts the column period");
#endif
    display_window.store(0, std::memory_order_relaxed);
    previous_open = 0;
    extended_open = 0;
    effect->set_scheduled_frame(0);
    effect->set_buffer_ready_hook(update_presentation);
    HS_CHECK(timer.begin(show_col, interval_us),
             "column IntervalTimer failed to start (no PIT channel)");
#if defined(USE_DMA_LEDS)
    uint32_t last_overrun = led_controller.get_overrun_count();
#endif
    while (millis() - start < duration_ms) {
      unsigned long t0 = micros();
      effect->draw_frame();
      unsigned long dt = micros() - t0;
      if (hs::debug) {
        Serial.print("ft ");
        Serial.println(dt);
#if defined(USE_DMA_LEDS)
        const uint32_t overruns = led_controller.get_overrun_count();
        if (overruns != last_overrun) {
          Serial.print("overrun ");
          Serial.println(overruns);
          last_overrun = overruns;
        }
#endif
      }
    }
    timer.end();
    effect->set_buffer_ready_hook(nullptr);
#if defined(USE_DMA_LEDS)
    auto &frame = led_controller.back_frame();
    for (int led = 0; led < S; ++led)
      frame.pack_pixel(led, Pixel{});
    while (!led_controller.transfer_idle()) {
    }
    (void)led_controller.submit_frame(false);
#else
    FastLED.showColor(CRGB(0, 0, 0));
#endif
    effect = nullptr;
  }

  /**
   * @brief Static function called by the IntervalTimer to display one column of
   * the frame.
   */
  static void show_col() {
    const int w = effect->width();
    const bool slow = effect->overrides_get_pixel();
    const Pixel *buf = slow ? nullptr : effect->display_buffer();
#if defined(USE_DMA_LEDS)
    auto &frame = led_controller.back_frame();
#endif
    x = pov::run_single_column<S>(
        x, w,
        [&](int column, int row) {
          return slow ? effect->get_pixel(column, row) : buf[row * w + column];
        },
        [&](int led, const Pixel &pixel) {
#if defined(USE_DMA_LEDS)
          frame.pack_pixel(led, pixel);
#else
          leds[led] =
              CRGB(linear16_to_linear8(pixel.r), linear16_to_linear8(pixel.g),
                   linear16_to_linear8(pixel.b));
#endif
        },
        [&] {
#if defined(USE_DMA_LEDS)
          (void)led_controller.submit_frame(effect->strobe_columns());
#else
          FastLED.show();
          if (effect->strobe_columns())
            FastLED.showColor(CRGB(0, 0, 0));
#endif
        },
        [&] {
          display_window.fetch_add(1, std::memory_order_relaxed);
          effect->advance_display();
        });
  }

#ifndef USE_DMA_LEDS
  static CRGB
      leds[S]; /**< Array holding the CRGB data for the physical LED strip. */
#endif
  /** @brief Display advances since run() started; ISR-written. */
  inline static std::atomic<uint32_t> display_window{0};
  /** @brief Last display_window value update_presentation() folded in. */
  inline static uint32_t previous_open = 0;
  /** @brief display_window widened to 64 bits. */
  inline static uint64_t extended_open = 0;

  /** @brief Buffer-ready hook: targets the next display window.
   * @param ready Effect whose back buffer is ready. */
  static void update_presentation(Effect &ready) {
    const uint32_t open = display_window.load(std::memory_order_relaxed);
    extended_open += static_cast<uint32_t>(open - previous_open);
    previous_open = open;
    const uint64_t target = extended_open + 1;
    ready.set_scheduled_frame(pov::next_single_scheduled_frame(
        ready.can_skip_frames(), target, ready.scheduled_frame()));
    ready.set_presentation_interval({pov::window_start_us(target, RPM),
                                     pov::window_start_us(target + 1, RPM)});
  }

  inline static IntervalTimer timer; ///< Column timer for the active show.
  static Effect *effect; /**< Currently running effect; the ISR only reads it.
                              Written only while the column timer is detached. */
  static int x; /**< Current column index being displayed (virtual position).
                     Seeded only while the column timer is detached. */
#if defined(USE_DMA_LEDS)
  static DMALEDController<S>
      led_controller; /**< HD107S DMA controller driving the physical strip. */
#endif
};

template <int S, int RPM> int POVDisplay<S, RPM>::x = 0;

template <int S, int RPM> Effect *POVDisplay<S, RPM>::effect = nullptr;

#ifndef USE_DMA_LEDS
template <int S, int RPM> CRGB POVDisplay<S, RPM>::leds[S];
#endif

#if defined(USE_DMA_LEDS)
// DMAMEM survives only on an explicit specialization, so each instantiating
// single-board target invokes HS_DEFINE_POV_SINGLE_LED_CONTROLLER(S, RPM) once
// at file scope.
#define HS_DEFINE_POV_SINGLE_LED_CONTROLLER(S, RPM)                            \
  template <> DMAMEM DMALEDController<S> POVDisplay<S, RPM>::led_controller {  \
    POVDisplay<S, RPM>::SPI_CLOCK_HZ                                           \
  }
#endif

#endif // ARDUINO
