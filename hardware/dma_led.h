/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file dma_led.h
 * @brief Non-blocking DMA LED controller for HD107S (APA102-compatible) LEDs.
 *
 * Only compiles on Teensy 4.x (ARDUINO defined); elsewhere this header is a
 * no-op.
 */

#ifdef ARDUINO

#include <Arduino.h>
#include <SPI.h>
#include <DMAChannel.h>
#include <atomic>
#include "core/platform/platform.h"

#include "hardware/hd107s_frame.h"

#include "hardware/dma_led_core.h"

// ============================================================================
// TeensySPIDMA — Low-level async DMA+SPI driver for Teensy 4.x
// ============================================================================

/**
 * @brief Manages a single DMA channel wired to LPSPI4 (SPI) for async
 *        byte-stream transmission.
 *
 * Usage (never spin from the column ISR; see transmit_async's @pre):
 *   if (spi.is_complete())
 *     spi.transmit_async(buffer, length);  // returns immediately
 *   else
 *     ...                                 // drop this frame; the caller decides whether to retry
 */
class TeensySPIDMA {
public:
  /**
   * @brief Constructs the DMA SPI driver with configurable SPI settings.
   * @param clock  SPI clock frequency in Hz (default: 12 MHz for HD107S).
   * @param order  Bit order (default: MSBFIRST).
   * @param mode   SPI mode (default: SPI_MODE0).
   */
  TeensySPIDMA(uint32_t clock = dma::DEFAULT_CLOCK_HZ, uint8_t order = MSBFIRST,
               uint8_t mode = SPI_MODE0)
      : transfer_complete(true), spi_settings(clock, order, mode) {}

  /**
   * @brief Initializes SPI and DMA hardware. Must be called from setup(),
   *        not from global constructors (peripherals may not be ready yet).
   *
   * Call exactly once; a second call traps.
   */
  void init() {
    HS_CHECK(!initialized, "TeensySPIDMA::init() called twice");
    HS_CHECK(instance == nullptr,
             "TeensySPIDMA: only one instance supported (shared DMA-completion "
             "ISR singleton)");
    initialized = true;
    instance = this;

    SPI.begin();
    SPI.beginTransaction(spi_settings);

    LPSPI4_DER |= LPSPI_DER_TDDE; // TX DMA request
    // RXMSK discards received frames: nothing drains the RX FIFO, so without it
    // the FIFO fills after 16 bytes. beginTransaction() clears NOSTALL while
    // MEN is disabled, so TX underruns pause the clock.
    LPSPI4_TCR = (LPSPI4_TCR & ~LPSPI_TCR_FRAMESZ(4095)) |
                 LPSPI_TCR_FRAMESZ(7) |
                 LPSPI_TCR_RXMSK; // 8-bit frames, TX-only

    dma_channel.begin(true);
    // The uint8_t cast is load-bearing: the 32-bit destination() overload sets
    // ATTR_DST to 32-bit transfers, conflicting with sourceBuffer()'s NBYTES=1
    // and raising an eDMA config error on enable — nothing transmits.
    dma_channel.destination(reinterpret_cast<volatile uint8_t &>(LPSPI4_TDR));
    dma_channel.triggerAtHardwareEvent(DMAMUX_SOURCE_LPSPI4_TX);
    dma_channel.disableOnCompletion();
    dma_channel.interruptAtCompletion();
    dma_channel.attachInterrupt(dma_isr);
  }

  /**
   * @brief Starts an async DMA transfer. Returns immediately.
   * @param data Pointer to byte buffer (must remain valid until complete).
   * @param len  Number of bytes to transmit.
   * @pre The caller has cleaned the buffer from cache; this method does not
   *      flush.
   * @pre No transfer is in flight (is_complete()). Never spin from the column
   *      ISR, which the DMA-completion ISR cannot preempt; a foreground wait
   *      with the column timer stopped is safe.
   */
  void transmit_async(const uint8_t *data, size_t len) {
    HS_CHECK(transfer_complete.load(std::memory_order_relaxed),
             "transmit_async entered with a transfer still in flight — "
             "submit_frame() must guard with is_complete()");
    transfer_complete.store(false, std::memory_order_relaxed);
    transfer_start_us = micros();
    dma_channel.sourceBuffer(data, len);
    dma_channel.enable();
  }

  /**
   * @brief Reports whether the in-flight transfer has finished.
   * @return true once the in-flight transfer's completion ISR has fired.
   */
  bool is_complete() const {
    return transfer_complete.load(std::memory_order_relaxed);
  }

  /**
   * @brief Traps once a polled in-flight transfer outlives the watchdog.
   */
  void check_stale_transfer() {
    if (transfer_complete.load(std::memory_order_relaxed))
      return;
    // no death case: Arduino-only DMA channel; timeout predicate is host-tested.
    HS_CHECK(
        !dma::transfer_stale(transfer_start_us, micros(),
                             dma::TRANSFER_WATCHDOG_US),
        "DMA channel wedged — in-flight transfer outlived the watchdog; completion ISR never fired");
  }

  /** @brief Sends a flushed black frame during fatal display shutdown.
   * @param data Prepacked, flushed black frame with static lifetime.
   * @param len Byte length of the frame.
   * @pre The display timer has been stopped. */
  HS_FLASH_MEMBER void park_black(const uint8_t *data, size_t len) {
    if (!initialized)
      return;
    const uint32_t channel_bit = uint32_t{1} << dma_channel.channel;
    constexpr uint32_t POLL_LIMIT = 100000;
    const auto wait_idle = [&] {
      // The completion ISR may be masked by the faulting interrupt.
      for (uint32_t remaining = POLL_LIMIT; remaining != 0; --remaining)
        if ((DMA_ERQ & channel_bit) == 0 &&
            (dma_channel.TCD->CSR & DMA_TCD_CSR_ACTIVE) == 0 &&
            (LPSPI4_SR & LPSPI_SR_MBF) == 0)
          return true;
      return false;
    };
    if (!wait_idle()) {
      dma_channel.disable();
      asm volatile("dsb" ::: "memory");
      if ((dma_channel.TCD->CSR & DMA_TCD_CSR_ACTIVE) != 0)
        return;
      LPSPI4_CR |= LPSPI_CR_RTF | LPSPI_CR_RRF;
      dma_channel.clearError();
    }
    dma_channel.clearInterrupt();
    dma_channel.clearComplete();
    dma_channel.sourceBuffer(data, len);
    dma_channel.enable();
    if (!wait_idle())
      dma_channel.disable();
  }

private:
  /**
   * @brief DMA completion ISR: clears the interrupt and marks the transfer done.
   * @details Dispatched via the singleton instance; runs in interrupt context.
   */
  static void dma_isr() {
    if (instance) {
      instance->dma_channel.clearInterrupt();
      instance->transfer_complete.store(true, std::memory_order_relaxed);
      // DMA_CINT is a posted write; without this the ISR can return before it
      // retires and the NVIC re-pends the interrupt it just cleared.
      asm volatile("dsb" ::: "memory");
    }
  }

  DMAChannel dma_channel{false}; /**< eDMA channel wired to LPSPI4 TX. */
  /**
   * @brief Completion flag handed between the DMA-completion ISR and the
   *        submitting context.
   * @details Does not order the buffer for the DMA engine; the caller's cache
   *          flush before transmit_async() does that.
   */
  std::atomic<bool> transfer_complete;
  /**
   * @brief micros() at which the in-flight transfer was enabled.
   * @details Owned by the submitting context: the column ISR while it runs,
   *          or the foreground once the column timer is stopped. Meaningful
   *          only while transfer_complete is false.
   */
  unsigned long transfer_start_us = 0;
  SPISettings
      spi_settings; /**< Cached SPI clock/bit-order/mode for this driver. */

  /**
   * @brief Single-init guard set once on the first (setup-time) init() call.
   * @details init() touches global SPI/DMA peripheral state that is not safe to
   *          re-run.
   */
  bool initialized = false;

  /**
   * @brief Singleton pointer for ISR callback dispatch. Exactly one
   *        TeensySPIDMA per image; init() traps on a second instance.
   * @details Written once from setup() before any ISR uses it.
   */
  static TeensySPIDMA *instance;
};

inline TeensySPIDMA *TeensySPIDMA::instance = nullptr;

// Included after TeensySPIDMA so its default transport resolves.
#include "hardware/dma_led_controller.h"

#endif // ARDUINO
