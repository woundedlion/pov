/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <type_traits>

#include "core/color/generative_palette.h"
#include "core/color/baked_palette.h"
#include "core/platform/attributes.h"

/**
 * @file palette_cycler.h
 * @brief Time-based palette cycling through a display LUT.
 */

/**
 * @brief Cycles a display LUT through a sequence of palettes over time.
 * @details Adjacent morph-compatible GenerativePalettes fade by key-space
 * morph, other pairs by baked-LUT crossfade. Entries are caller-owned, must
 * outlive the cycler, and must remain unchanged between init() calls. Outside a
 * fade, after step(), the display LUT is a bit-exact bake of the current entry;
 * after advance_without_display() it holds the last displayed bake until the
 * next step().
 */
class PaletteCycler {
public:
  static constexpr int MAX_ENTRIES = 8; ///< Roster capacity.
  static constexpr float MAX_SPEED =
      4096.0f; ///< Maximum frame advance per step.

  PaletteCycler() = default;
  // The display and fade LUTs and the morph slots are arena handles, so a copy
  // would drive the original's bakes.
  PaletteCycler(const PaletteCycler &) = delete;
  PaletteCycler &operator=(const PaletteCycler &) = delete;

  /**
   * @brief Tagged reference to one palette of any kind.
   */
  struct Entry {
    const Palette *source = nullptr; /**< Sampled source; null for prebaked. */
    const GenerativePalette *generative =
        nullptr; /**< Set when the source is generative. */
    const BakedPalette *baked = nullptr; /**< Prebaked LUT; null otherwise. */

    Entry() = default;
    /**
     * @brief References a generative palette, eligible for key morphs.
     * @param palette Borrowed palette; must outlive the cycler.
     */
    Entry(const GenerativePalette &palette)
        : source(&palette), generative(&palette) {}
    /**
     * @brief References a sampled palette source.
     * @param palette Borrowed palette; must outlive the cycler.
     */
    Entry(const Palette &palette) : source(&palette) {}
    /**
     * @brief References a prebaked LUT.
     * @param palette Borrowed table; must outlive the cycler.
     */
    Entry(const BakedPalette &palette) : baked(&palette) {}

    // The referenced palette must outlive the cycler; reject temporaries.
    Entry(const GenerativePalette &&) = delete;
    Entry(const Palette &&) = delete;
    Entry(const BakedPalette &&) = delete;
  };

  /**
   * @brief Conservative arena byte budget for the display LUT allocated by
   * init().
   * @return Byte budget.
   */
  static constexpr size_t display_arena_bytes() {
    return BakedPalette::required_arena_bytes();
  }

  /** @brief Conservative extra arena byte budget when any adjacent pair fades by
   *  LUT crossfade rather than key morph.
   *  @return Byte budget.
   */
  static constexpr size_t crossfade_arena_bytes() {
    return 2 * BakedPalette::required_arena_bytes();
  }

  /**
   * @brief Conservative extra arena byte budget when any adjacent pair
   * key-morphs.
   * @return Byte budget.
   */
  static constexpr size_t morph_arena_bytes() {
    return sizeof(GenerativePalette) + alignof(GenerativePalette);
  }

  /** @brief Conservative arena byte budget for init(). @return Byte budget. */
  static constexpr size_t required_arena_bytes() {
    return display_arena_bytes() + crossfade_arena_bytes() +
           morph_arena_bytes();
  }

  /**
   * @brief Conservative arena byte budget for init_generated().
   * @return Byte budget.
   */
  static constexpr size_t generated_arena_bytes() {
    return display_arena_bytes() + 3 * morph_arena_bytes();
  }

  /**
   * @brief Fills @p out with palette number @p sequence of a generated cycle.
   * @details Successive palettes must be morph-compatible; the cycler
   * fail-fast checks each retarget.
   */
  using NextPaletteFn = void (*)(void *context, uint32_t sequence,
                                 GenerativePalette &out);

  /**
   * @brief Roster cycle settings for init().
   * @details Fields without a default are required.
   */
  struct RosterSpec {
    /// Caller-owned entries, [1, MAX_ENTRIES] of them; must outlive the
    /// cycler. One entry shows a static palette.
    std::span<const Entry> entries;
    /// Hold steps before fading, with a minimum of one step; 0 and 1 both
    /// begin the next fade on the next step.
    int dwell_frames;
    /// Frames each fade spans, >= 1.
    int fade_frames;
    /// Easing over fade progress; null is linear.
    float (*easing)(float) = nullptr;
    /// Pause gate; freezes step() while set and true.
    const bool *paused = nullptr;
  };

  /**
   * @brief Generated cycle settings for init_generated().
   * @details Fields without a default are required.
   */
  struct GeneratedSpec {
    /// Fills palette number `sequence`; called with 0 and 1 by
    /// init_generated(), then once per completed fade. Successors must be
    /// morph-compatible.
    NextPaletteFn next;
    /// Opaque caller-owned state forwarded to next.
    void *context = nullptr;
    /// Hold steps before fading, with a minimum of one step; 0 and 1 both
    /// begin the next fade on the next step.
    int dwell_frames;
    /// Frames each fade spans, >= 1.
    int fade_frames;
    /// Easing over fade progress; null is linear.
    float (*easing)(float) = nullptr;
    /// Pause gate; freezes step() while set and true.
    const bool *paused = nullptr;
    /// Frames between display bakes, in [1, 255] and at most fade_frames. The
    /// timeline advances every frame; fade endpoints always bake exactly.
    int display_interval_frames = 1;
  };

  /**
   * @brief Allocates the display LUT and enters the first entry's dwell.
   * @param arena Arena for the display, two endpoint scratch LUTs if any pair
   * needs a LUT crossfade, and a morph scratch palette if any pair key-morphs.
   * @param spec Entries, timing and pause gate.
   */
  HS_FLASH_MEMBER void init(Arena &arena, const RosterSpec &spec) {
    const Entry *entry_list = spec.entries.data();
    const int count = static_cast<int>(spec.entries.size());
    HS_CHECK(entry_list != nullptr && count >= 1 && count <= MAX_ENTRIES,
             "PaletteCycler entry count must be in [1, MAX_ENTRIES]");
    reset_timeline(spec.dwell_frames, spec.fade_frames, spec.easing,
                   spec.paused);
    for (int i = 0; i < count; ++i)
      HS_CHECK(entry_list[i].source != nullptr ||
                   entry_list[i].baked != nullptr,
               "PaletteCycler entry references no palette");
    entries = entry_list;
    entry_count = count;
    provider = nullptr;
    display_interval = 1;
    provider_context = nullptr;
    from_slot = nullptr;
    to_slot = nullptr;
    morph = nullptr;
    next_sequence = 0;

    key_morph_mask = 0;
    bool crossfades = false;
    if (entry_count > 1) {
      for (int i = 0; i < entry_count; ++i) {
        const Entry &a = entries[i];
        const Entry &b = entries[next_of(i)];
        if (a.generative != nullptr && b.generative != nullptr &&
            a.generative->morph_compatible(*b.generative))
          key_morph_mask |= 1u << i;
        else
          crossfades = true;
      }
    }

    bake_entry(display, arena, entries[0]);
    ++generation;
    if (crossfades) {
      bake_entry(fade_from, arena, entries[0]);
      bake_entry(fade_to, arena, entries[0]);
    }
    if (key_morph_mask != 0)
      morph = allocate_palette(arena);
  }

  /**
   * @brief Allocates the display LUT and enters a provider-generated cycle.
   * @param arena Arena the display, morph scratch, and two palette slots are
   * allocated from.
   * @param spec Provider, timing, pause gate and display cadence.
   */
  HS_FLASH_MEMBER void init_generated(Arena &arena, const GeneratedSpec &spec) {
    const NextPaletteFn next_fn = spec.next;
    const int display_interval_frames = spec.display_interval_frames;
    HS_CHECK(next_fn != nullptr,
             "PaletteCycler generated cycle needs a provider");
    reset_timeline(spec.dwell_frames, spec.fade_frames, spec.easing,
                   spec.paused);
    HS_CHECK(display_interval_frames >= 1 &&
                 display_interval_frames <= spec.fade_frames &&
                 display_interval_frames <= std::numeric_limits<uint8_t>::max(),
             "PaletteCycler display interval must fit its fade and uint8_t");
    display_interval = static_cast<uint8_t>(display_interval_frames);
    entries = nullptr;
    entry_count = 0;
    key_morph_mask = 0;
    provider = next_fn;
    provider_context = spec.context;
    next_sequence = 2;

    from_slot = allocate_palette(arena);
    to_slot = allocate_palette(arena);
    morph = allocate_palette(arena);
    provider(provider_context, 0, *from_slot);
    provider(provider_context, 1, *to_slot);
    HS_CHECK(from_slot->morph_compatible(*to_slot),
             "PaletteCycler generated palettes must be morph-compatible");
    display.bake(arena, *from_slot);
    ++generation;
  }

  /**
   * @brief Advances the cycle by @p speed frames.
   * @details The cycle clock freezes while a wired pause flag is set or
   * @p speed is 0. A dirty display still rebuilds at its held phase. Steps
   * ending outside a fade or exactly on a fade boundary show an exact bake
   * of the current entry. A speed above 1 can cross a boundary and sample
   * the next fade at the step's final phase.
   * @param speed Frame advance in [0, PaletteCycler::MAX_SPEED].
   */
  HS_FLASH_MEMBER void step(float speed = 1.0f) {
    HS_PROFILE(palette_cycle_step);
    if (!advance_clock(true, speed))
      return;
    if (display_interval > 1 && !display_dirty && frame % display_interval != 0)
      return;
    const float w = fade_weight();
    if (provider != nullptr) {
      morph->morph_palettes(*from_slot, *to_slot, w);
      rebake_display(*morph);
    } else if ((key_morph_mask & (1u << current)) != 0) {
      HS_AUDIT_CHECK(
          entries[current].generative->morph_compatible(
              *entries[next_of(current)].generative),
          "PaletteCycler borrowed palette policy changed after init");
      morph->morph_palettes(*entries[current].generative,
                            *entries[next_of(current)].generative, w);
      rebake_display(*morph);
    } else {
      display.rebake_crossfade(fade_from, fade_to, w);
      ++generation;
    }
    display_dirty = false;
  }

  /** @brief Advances the cycle without rebuilding the display LUT.
   *  @details Timeline and provider state still land exactly. A later step()
   *  immediately rebuilds the display at its current sampled phase.
   *  @param speed Frame advance in [0, PaletteCycler::MAX_SPEED]. */
  HS_FLASH_MEMBER void advance_without_display(float speed = 1.0f) {
    if (advance_clock(false, speed))
      display_dirty = true;
  }

  /**
   * @brief The display LUT effects shade from.
   * @return The display LUT.
   */
  const BakedPalette &palette() const { return display; }

  /** @brief Counter incremented on every display-LUT bake; a cache key for
   *  tables derived from palette().
   *  @return Bake count.
   */
  uint32_t bake_generation() const { return generation; }

  /** @brief Sets generated endpoint chroma and rebakes the current display.
   *  @param chroma Chroma in [0, 1] in the generated palette's `ChromaBasis`.
   *  @details Valid after init_generated(). Skips the rebake while a display
   *  rebuild is already pending, which the next step() serves at the new
   *  chroma. */
  HS_FLASH_MEMBER void set_generated_chroma(float chroma) {
    const bool pending = display_dirty;
    defer_generated_chroma(chroma);
    if (pending)
      return;
    display_dirty = false;
    rebuild_generated_display();
  }

  /** @brief Sets generated endpoint chroma for the next step() rebuild.
   * @param chroma Chroma in [0, 1] in the generated palette's `ChromaBasis`.
   * @details Valid after init_generated(). */
  HS_FLASH_MEMBER void defer_generated_chroma(float chroma) {
    HS_CHECK(from_slot != nullptr && to_slot != nullptr && morph != nullptr,
             "PaletteCycler chroma needs a generated cycle");
    from_slot->set_constant_chroma(chroma);
    to_slot->set_constant_chroma(chroma);
    display_dirty = true;
  }

  /** @brief Replaces both generated endpoints for the next visible step().
   * @param from Fade w = 0 endpoint.
   * @param to Fade w = 1 endpoint.
   * @pre init_generated() has run. */
  HS_FLASH_MEMBER void defer_generated_endpoints(const GenerativePalette &from,
                                                 const GenerativePalette &to) {
    HS_CHECK(from_slot != nullptr && to_slot != nullptr && morph != nullptr,
             "PaletteCycler restore needs a generated cycle");
    HS_CHECK(from.morph_compatible(to),
             "PaletteCycler restored palettes must be morph-compatible");
    *from_slot = from;
    *to_slot = to;
    display_dirty = true;
  }

  /** @brief Index of the roster entry currently dwelt on or faded away from.
   *  @details Always 0 for a generated cycle (init_generated()).
   *  @return Roster index.
   */
  int current_index() const { return current; }

  /**
   * @brief True while a fade toward the next entry is in flight.
   * @return Whether a fade is active.
   */
  bool fading() const { return fade_active; }

  /** @brief Serializable timeline state of a generated cycle. */
  struct GeneratedClock {
    uint32_t frame = 0;         ///< Frame within the current dwell or fade.
    uint32_t next_sequence = 2; ///< Sequence of the next provider call; >= 2.
    bool fade_active = false;   ///< Whether a fade is in flight.
    bool display_dirty = false; ///< Whether the display LUT is stale.
    float sub_frame = 0.0f;     ///< Fractional frame progress in [0, 1).
  };

  /**
   * @brief Captures the generated-cycle timeline.
   * @return The current clock.
   */
  GeneratedClock generated_clock() const {
    return {static_cast<uint32_t>(frame), next_sequence, fade_active,
            display_dirty, sub_frame};
  }

  /**
   * @brief Whether @p clock is a reachable state for the given timing.
   * @param clock Clock to check.
   * @param dwell_frames Hold frames between fades; minimum 1 is applied.
   * @param fade_frames Frames each fade spans.
   * @return True when `next_sequence` >= 2, `frame` is inside its phase, and
   *         `sub_frame` is finite in [0, 1).
   */
  static bool valid_generated_clock(const GeneratedClock &clock,
                                    uint32_t dwell_frames,
                                    uint32_t fade_frames) {
    return clock.next_sequence >= 2 &&
           clock.frame < (clock.fade_active
                              ? fade_frames
                              : std::max(uint32_t{1}, dwell_frames)) &&
           std::isfinite(clock.sub_frame) && clock.sub_frame >= 0.0f &&
           clock.sub_frame < 1.0f;
  }

  /**
   * @brief Restores a generated cycle's timeline and endpoints, and rebakes
   * the display LUT.
   * @param clock Timeline to restore; check with valid_generated_clock().
   * @param from Fade w = 0 endpoint.
   * @param to Fade w = 1 endpoint.
   * @pre init_generated() has run.
   */
  HS_FLASH_MEMBER void restore_generated(const GeneratedClock &clock,
                                         const GenerativePalette &from,
                                         const GenerativePalette &to) {
    HS_CHECK(std::isfinite(clock.sub_frame) && clock.sub_frame >= 0.0f &&
                 clock.sub_frame < 1.0f,
             "PaletteCycler sub_frame must be finite and in [0, 1)");
    defer_generated_endpoints(from, to);
    frame = static_cast<int>(clock.frame);
    sub_frame = clock.sub_frame;
    next_sequence = clock.next_sequence;
    fade_active = clock.fade_active;
    display_dirty = clock.display_dirty;
    rebuild_generated_display();
  }

  /** @brief Captures a live generated cycle in an independently owned cycle.
   * @param source Generated cycle to copy. */
  HS_FLASH_MEMBER void copy_generated(const PaletteCycler &source) {
    HS_CHECK(source.from_slot != nullptr && source.to_slot != nullptr,
             "PaletteCycler copy needs a generated source");
    restore_generated(source.generated_clock(), *source.from_slot,
                      *source.to_slot);
  }

private:
  HS_FLASH_MEMBER void reset_timeline(int dwell_frames, int fade_frames,
                                      float (*easing)(float),
                                      const bool *paused) {
    HS_CHECK(dwell_frames >= 0 && fade_frames >= 1,
             "PaletteCycler dwell must be >= 0 and fade >= 1 frames");
    dwell = dwell_frames;
    fade = fade_frames;
    this->easing = easing;
    this->paused = paused;
    current = 0;
    frame = 0;
    fade_active = false;
    display_dirty = false;
    sub_frame = 0.0f;
  }

  __attribute__((always_inline)) inline bool advance_clock(bool update_display,
                                                           float speed) {
    HS_CHECK(std::isfinite(speed) && speed >= 0.0f,
             "PaletteCycler speed must be finite and >= 0");
    HS_CHECK(speed <= MAX_SPEED, "PaletteCycler speed exceeds MAX_SPEED");
    const bool held = (paused != nullptr && *paused) || speed == 0.0f ||
                      (provider == nullptr && entry_count < 2);
    if (!held && (speed != 1.0f || sub_frame != 0.0f))
      return advance_clock_scaled(update_display, speed);
    if (update_display && display_dirty && !fade_active) {
      rebake_current_endpoint();
      display_dirty = false;
    }
    if (held)
      return update_display && display_dirty && fade_active;
    ++frame;
    if (!fade_active) {
      if (frame >= dwell) {
        if (provider == nullptr)
          begin_fade();
        fade_active = true;
        frame = 0;
      }
      return false;
    }
    if (frame >= fade) {
      finish_fade(update_display);
      return false;
    }
    return true;
  }

  HS_FLASH_MEMBER bool advance_clock_scaled(bool update_display, float speed) {
    const int effective_dwell = std::max(1, dwell);
    const bool was_fading = fade_active;
    const int prev_bucket = was_fading ? frame / display_interval : 0;
    float remaining = speed;
    while (remaining > 0.0f) {
      const int limit = fade_active ? fade : effective_dwell;
      const float advance = sub_frame + remaining;
      const int whole = static_cast<int>(advance);
      const int frames_to_end = limit - frame;
      if (whole < frames_to_end) {
        frame += whole;
        sub_frame = advance - static_cast<float>(whole);
        break;
      }
      remaining = advance - static_cast<float>(frames_to_end);
      if (!fade_active) {
        if (provider == nullptr)
          begin_fade();
        fade_active = true;
        frame = 0;
        sub_frame = 0.0f;
      } else {
        finish_fade(false);
      }
    }
    if (!fade_active || (frame == 0 && sub_frame == 0.0f)) {
      if (update_display && display_dirty) {
        rebake_current_endpoint();
        display_dirty = false;
      }
      return false;
    }
    if (!update_display)
      return true;
    if (display_dirty || display_interval == 1)
      return true;
    const int new_bucket = frame / display_interval;
    if (new_bucket != prev_bucket) {
      display_dirty = true;
      return true;
    }
    return false;
  }

  __attribute__((always_inline)) inline float fade_weight() const {
    if (display_interval == 1) {
      const float position = static_cast<float>(frame) + sub_frame;
      if (position == 0.0f)
        return 0.0f;
      const float progress = position / static_cast<float>(fade);
      return easing != nullptr ? easing(progress) : progress;
    }
    const int display_frame = frame - frame % display_interval;
    if (display_frame == 0)
      return 0.0f;
    const float progress =
        static_cast<float>(display_frame) / static_cast<float>(fade);
    return easing != nullptr ? easing(progress) : progress;
  }

  HS_FLASH_MEMBER void rebake_current_endpoint() {
    if (provider != nullptr)
      rebake_display(*from_slot);
    else
      rebake_display_entry(entries[current]);
  }

  int next_of(int index) const {
    return index + 1 == entry_count ? 0 : index + 1;
  }

  HS_FLASH_MEMBER void rebuild_generated_display() {
    if (fade_active) {
      const float weight = fade_weight();
      morph->morph_palettes(*from_slot, *to_slot, weight);
      rebake_display(*morph);
    } else {
      rebake_display(*from_slot);
    }
  }

  HS_FLASH_MEMBER void rebake_display(const GenerativePalette &source) {
    display.rebake(source);
    ++generation;
  }

  HS_FLASH_MEMBER void rebake_display_entry(const Entry &entry) {
    rebake_entry(display, entry);
    ++generation;
  }

  HS_FLASH_MEMBER static GenerativePalette *allocate_palette(Arena &arena) {
    return arena.make<GenerativePalette>();
  }

  HS_FLASH_MEMBER void finish_fade(bool update_display = true) {
    if (provider != nullptr) {
      if (update_display)
        rebake_display(*to_slot);
      GenerativePalette *retired = from_slot;
      from_slot = to_slot;
      to_slot = retired;
      provider(provider_context, next_sequence++, *to_slot);
      HS_CHECK(from_slot->morph_compatible(*to_slot),
               "PaletteCycler generated palette breaks morph compatibility");
    } else {
      if (update_display)
        rebake_display_entry(entries[next_of(current)]);
      current = next_of(current);
    }
    display_dirty = !update_display;
    fade_active = false;
    frame = 0;
    sub_frame = 0.0f;
  }

  HS_FLASH_MEMBER static void bake_entry(BakedPaletteStorage &lut, Arena &arena,
                                         const Entry &entry) {
    if (entry.baked != nullptr)
      lut.clone_from(*entry.baked, arena);
    else if (entry.generative != nullptr)
      lut.bake(arena, *entry.generative);
    else
      lut.bake(arena, *entry.source);
  }

  // Generative entries bake through their concrete type: the mirror and loop
  // domain shortcuts, and a loop's exact seam entry, need it.
  HS_FLASH_MEMBER static void rebake_entry(BakedPaletteStorage &lut,
                                           const Entry &entry) {
    if (entry.baked != nullptr)
      lut.rebake_copy(*entry.baked);
    else if (entry.generative != nullptr)
      lut.rebake(*entry.generative);
    else
      lut.rebake(*entry.source);
  }

  HS_FLASH_MEMBER void begin_fade() {
    if ((key_morph_mask & (1u << current)) != 0)
      return;
    rebake_entry(fade_from, entries[current]);
    rebake_entry(fade_to, entries[next_of(current)]);
  }

  const Entry *entries = nullptr; /**< Caller-owned entry array. */
  BakedPaletteStorage display; /**< The LUT handed to shaders via palette(). */
  BakedPaletteStorage fade_from; /**< Crossfade w = 0 endpoint scratch. */
  BakedPaletteStorage fade_to;   /**< Crossfade w = 1 endpoint scratch. */
  /** @brief Arena-owned key-morph scratch rebaked into the display; allocated
   *  by init_generated() and by init() when some pair key-morphs. */
  GenerativePalette *morph = nullptr;
  NextPaletteFn provider = nullptr; /**< Generated-cycle palette source. */
  void *provider_context = nullptr; /**< Caller state handed to the provider. */
  GenerativePalette *from_slot = nullptr; /**< Generated fade w = 0 endpoint. */
  GenerativePalette *to_slot = nullptr;   /**< Generated fade w = 1 endpoint. */
  uint32_t next_sequence = 0; /**< Sequence number of the next provider call. */
  uint32_t generation = 0;    /**< Display-LUT bakes performed so far. */
  float (*easing)(float) = nullptr; /**< Fade easing; null = linear. */
  const bool *paused = nullptr; /**< Optional pause gate; null = always runs. */
  int entry_count = 0;
  int dwell = 0;          /**< Hold steps between fades; effective minimum 1. */
  int fade = 0;           /**< Frames each fade spans. */
  int frame = 0;          /**< Frame counter within the current phase. */
  float sub_frame = 0.0f; /**< Fractional frame progress in [0, 1). */
  int current = 0;        /**< Entry dwelt on or faded away from. */
  uint8_t key_morph_mask = 0; /**< Bit i: entry i fades to its successor by
                                 key morph rather than LUT crossfade. */
  static_assert(MAX_ENTRIES <= 8 * static_cast<int>(sizeof(key_morph_mask)),
                "key_morph_mask needs one bit per entry; widen it alongside "
                "MAX_ENTRIES");
  bool fade_active = false;
  bool display_dirty = false;
  uint8_t display_interval = 1; ///< Frames between generated display bakes.
};

/** @brief A fixed harmony or Journey's variable three-key gradients. */
struct PaletteCycleStyle {
  /// Empty for Journey.
  std::optional<PaletteHarmony> harmony;
  float diversity = 1.0f; ///< Fraction of the full hue spread.
  float contrast = 0.75f; ///< Lightness span control.

  constexpr bool operator==(const PaletteCycleStyle &) const = default;

  /** @brief Builds an endpoint of the shared palette clock.
   * @param sequence Zero-based endpoint index.
   * @param hue Fixed harmony's base wheel position.
   * @param chroma Chroma control in [0, 1].
   * @return Perceptual gradient at this endpoint. */
  HS_FLASH_MEMBER GenerativePalette endpoint(uint32_t sequence, uint32_t hue,
                                             float chroma) const {
    if (harmony)
      return GenerativePalette{PaletteRecipes::profile(
          PaletteDomain::STRAIGHT, *harmony, AxisCurve::ASCENDING,
          PaletteRecipes::hue_turns(hue), chroma)};
    return journey(sequence, chroma);
  }

private:
  HS_FLASH_MEMBER GenerativePalette journey(uint32_t sequence,
                                            float chroma) const {
    // Each lap transposes the walk by 99 wheel steps, including across the seam.
    static constexpr uint8_t JOURNEY_HUES[] HS_PROGMEM_UNIQUE(JOURNEY_HUES) = {
        190, 152, 120, 38,  6,   51,  145, 211, 193, 250, 12,  87,  156, 230,
        34,  123, 176, 214, 239, 55,  37,  102, 122, 80,  62,  6,   202, 130,
        46,  70,  146, 175, 89,  28,  242, 223, 7,   237, 142, 110, 40,  203,
        152, 130, 205, 234, 184, 202, 12,  63,  108, 151, 172, 132, 79,  4,
        175, 99,  82,  146, 213, 191, 132, 40,  238, 188, 167, 76,  43,  90,
        63,  245, 223, 168, 97,  10,  214, 132, 114, 190, 9,   77,  117, 155,
        249, 54,  36,  226, 2,   32,  80,  152, 211, 35,  116, 176, 195, 140,
        158, 114, 90,  127, 67,  240, 173, 149, 69,  39,  3,   218, 181, 111,
        31,  207, 138, 104, 56,  74,  18,  187, 220, 33,  71,  156, 227, 210,
        255, 18,  233, 253, 173, 89,  112, 73,  234, 172, 151, 192, 173, 129,
        148, 104, 20,  255, 40,  81,  62,  106, 133, 218, 38,  120, 182, 10,
        85,  171, 200, 238, 5,   62,  33,  243, 150, 114, 77,  100, 55,  226,
        186, 147, 56,  6,   208, 161, 92,  9,   186, 125, 99,  32,  5,   78,
        137, 210, 26,  81,  101, 176, 238, 43,  136, 180, 215, 241, 21,  47,
        86,  60,  225, 153, 64,  46,  114, 95,  137, 118, 61,  5,   181, 123,
        154, 179, 101, 14,  204, 159, 136, 204, 34,  102, 135, 83,  101, 177,
        252, 41,  21,  228, 191, 215, 252, 19,  78,  60,  114, 89,  38,  66,
        95,  141, 195, 251, 233, 45,  139, 170, 213, 194, 121, 63,  1,   173,
        125, 143, 60,  77,
    };
    static_assert(std::size(JOURNEY_HUES) == 256);
    const auto hue = [](uint32_t index) {
      return (JOURNEY_HUES[index & 255u] + 99u * (index >> 8)) & 255u;
    };
    const uint32_t center = hue(sequence + 1);
    const float middle = PaletteRecipes::hue_turns(center);
    const uint32_t n = sequence & 255u;
    const auto phase = [n](unsigned step) {
      return PaletteRecipes::hue_turns(n * step);
    };
    const float low = 0.37f - 0.31f * contrast + 0.14f * phase(107);
    const float high = 0.66f + 0.30f * contrast - 0.12f * phase(151);
    PaletteRecipe recipe;
    recipe.hue.mode = HueMode::CUSTOM;
    recipe.lightness.curve = AxisCurve::CUSTOM;
    recipe.lightness.custom = {
        low, low + (high - low) * (0.33f + 0.40f * phase(71)), high};
    recipe.chroma.axis.curve = AxisCurve::CUSTOM;
    for (unsigned key = 0; key < 3; ++key) {
      const int delta =
          static_cast<int>((hue(sequence + key) - center + 128u) & 255u) - 128;
      const float offset = delta / 256.0f;
      recipe.hue.custom_turns[key] = middle + offset * diversity;
      const float saturation =
          PaletteRecipes::hue_turns(n * (53 + key * 22) + key * 137 + 66);
      recipe.chroma.axis.custom[key] = std::min(
          recipe.chroma.headroom, chroma * (0.55f + 1.02f * saturation));
    }
    return GenerativePalette{recipe};
  }
};

/** @brief Synchronized cycling palettes for the shader interpreter. */
class GeneratedPaletteBank {
public:
  /// Largest accepted sequence leaves at least half the counter before wrap.
  static constexpr uint32_t MAX_SNAPSHOT_SEQUENCE = uint32_t{1} << 31;
  /// Base-hue advance per generated palette, in 1/256-turn wheel steps.
  static constexpr uint32_t HUE_STEP = 159;
  static constexpr int DWELL_FRAMES = 0;  ///< Hold frames between fades.
  static constexpr int FADE_FRAMES = 600; ///< Frames each fade spans.

  /** @brief Serializable state of the three fixed-harmony cycles.
   *  Journey shares the first clock. */
  struct Snapshot {
    float chroma = 0.0f; ///< Shared chroma control in [0, 1].
    /// Current target hue per cycle (triadic, complementary, analogous),
    /// wheel steps.
    std::array<uint32_t, 3> hues{};
    /// Timeline per cycle, same order as `hues`.
    std::array<PaletteCycler::GeneratedClock, 3> cycles{};
  };

  /**
   * @brief Captures the shared clocks. Journey follows the first clock.
   * @return Chroma, hues and clocks of the fixed harmonies.
   */
  Snapshot snapshot() const {
    Snapshot state{chroma,
                   {},
                   {triadic.generated_clock(), complementary.generated_clock(),
                    analogous.generated_clock()}};
    for (size_t i = 0; i < state.cycles.size(); ++i) {
      auto &sequence = state.cycles[i].next_sequence;
      if (sequence > MAX_SNAPSHOT_SEQUENCE) {
        // Preserve both bound endpoints and the transposition of Journey's walk.
        sequence = 2 + (sequence - 2) % 65536;
      }
      state.hues[i] = (sequence - 1) * HUE_STEP;
    }
    return state;
  }

  /**
   * @brief Whether @p snapshot is a state this bank can reach.
   * @param snapshot Snapshot to check.
   * @return True when chroma is in [0, 1], the clocks have sequence headroom,
   * and the clocks agree with each other and with their hues.
   */
  static bool valid_snapshot(const Snapshot &snapshot) {
    if (!std::isfinite(snapshot.chroma) || snapshot.chroma < 0.0f ||
        snapshot.chroma > 1.0f)
      return false;
    const auto &first = snapshot.cycles.front();
    if (first.next_sequence > MAX_SNAPSHOT_SEQUENCE ||
        !PaletteCycler::valid_generated_clock(first, DWELL_FRAMES, FADE_FRAMES))
      return false;
    const uint32_t hue = (first.next_sequence - 1) * HUE_STEP;
    for (size_t index = 0; index < snapshot.cycles.size(); ++index) {
      const auto &clock = snapshot.cycles[index];
      if (clock.frame != first.frame ||
          clock.next_sequence != first.next_sequence ||
          clock.fade_active != first.fade_active ||
          clock.sub_frame != first.sub_frame || snapshot.hues[index] != hue)
        return false;
    }
    return true;
  }

  /** @brief Replaces endpoints at the current clock for the next visible step.
   * @param cycler Initialized generated cycle.
   * @param hue Target palette hue in wheel steps.
   * @param style Endpoint generator settings.
   * @param chroma Chroma control in [0, 1]. */
  HS_FLASH_MEMBER static void defer_cycler(PaletteCycler &cycler, uint32_t hue,
                                           PaletteCycleStyle style,
                                           float chroma) {
    const uint32_t target = cycler.generated_clock().next_sequence - 1;
    cycler.defer_generated_endpoints(
        style.endpoint(target - 1, hue - HUE_STEP, chroma),
        style.endpoint(target, hue, chroma));
  }

  /** @brief Rebuilds one generated cycle's endpoints without advancing its clock.
   * @param cycler Initialized generated cycle.
   * @param clock Timeline to restore.
   * @param hue Target palette hue in wheel steps.
   * @param style Endpoint generator settings.
   * @param chroma Chroma control in [0, 1]. */
  HS_FLASH_MEMBER static void
  restore_cycler(PaletteCycler &cycler,
                 const PaletteCycler::GeneratedClock &clock, uint32_t hue,
                 PaletteCycleStyle style, float chroma) {
    const auto from =
        style.endpoint(clock.next_sequence - 2, hue - HUE_STEP, chroma);
    const auto to = style.endpoint(clock.next_sequence - 1, hue, chroma);
    cycler.restore_generated(clock, from, to);
  }

  /**
   * @brief Restores synchronized cycles and rebakes their displays.
   * @param snapshot State to restore; check with valid_snapshot().
   * @param diversity Journey hue spread from the shader parameters.
   * @param contrast Journey lightness span from the shader parameters.
   * @pre init() has run.
   */
  HS_FLASH_MEMBER void restore_snapshot(const Snapshot &snapshot,
                                        float diversity = 1.0f,
                                        float contrast = 0.75f) {
    journey_style = {std::nullopt, diversity, contrast};
    chroma = snapshot.chroma;
    const auto restore = [&](PaletteCycler &cycler, size_t index,
                             PaletteHarmony harmony) {
      restore_cycler(cycler, snapshot.cycles[index], snapshot.hues[index],
                     {harmony}, chroma);
    };
    restore(triadic, 0, PaletteHarmony::TRIADIC);
    restore(complementary, 1, PaletteHarmony::COMPLEMENTARY);
    restore(analogous, 2, PaletteHarmony::ANALOGOUS);
    const auto &clock = snapshot.cycles[0];
    restore_cycler(journey_cycle, clock, (clock.next_sequence - 1) * HUE_STEP,
                   journey_style, chroma);
  }

  GeneratedPaletteBank() = default;
  // init() hands this to every cycler as its provider context.
  GeneratedPaletteBank(const GeneratedPaletteBank &) = delete;
  GeneratedPaletteBank &operator=(const GeneratedPaletteBank &) = delete;

  /**
   * @brief Conservative arena byte budget for four generated cyclers.
   * @return Byte budget.
   */
  static constexpr size_t required_arena_bytes() {
    return 4 * PaletteCycler::generated_arena_bytes();
  }

  /**
   * @brief Starts every cycle at its first endpoint.
   * @param arena Arena for the cyclers' LUTs and slots; see
   *        required_arena_bytes().
   * @param chroma Chroma control in [0, 1].
   * @param easing Fade easing; null = linear.
   */
  HS_FLASH_MEMBER void init(Arena &arena, float chroma,
                            float (*easing)(float)) {
    journey_style = {};
    this->chroma = chroma;
    journey_cycle.init_generated(arena, {.next = next_journey,
                                         .context = this,
                                         .dwell_frames = DWELL_FRAMES,
                                         .fade_frames = FADE_FRAMES,
                                         .easing = easing});
    triadic.init_generated(arena, {.next = next<PaletteHarmony::TRIADIC>,
                                   .context = this,
                                   .dwell_frames = DWELL_FRAMES,
                                   .fade_frames = FADE_FRAMES,
                                   .easing = easing});
    complementary.init_generated(arena,
                                 {.next = next<PaletteHarmony::COMPLEMENTARY>,
                                  .context = this,
                                  .dwell_frames = DWELL_FRAMES,
                                  .fade_frames = FADE_FRAMES,
                                  .easing = easing});
    analogous.init_generated(arena, {.next = next<PaletteHarmony::ANALOGOUS>,
                                     .context = this,
                                     .dwell_frames = DWELL_FRAMES,
                                     .fade_frames = FADE_FRAMES,
                                     .easing = easing});
  }

  /**
   * @brief Advances all cycles by @p speed frames and rebakes the visible
   *        cycles.
   * @tparam PaletteMode Enum with TRIADIC, COMPLEMENTARY, ANALOGOUS and JOURNEY.
   * @param visible Cycle whose display LUT is kept current.
   * @param second Additional visible cycle during a palette transition.
   * @param speed Frame advance in [0, PaletteCycler::MAX_SPEED].
   */
  template <typename PaletteMode>
  void
  step(PaletteMode visible,
       std::optional<std::type_identity_t<PaletteMode>> second = std::nullopt,
       float speed = 1.0f) {
    step_one(triadic,
             visible == PaletteMode::TRIADIC || second == PaletteMode::TRIADIC,
             speed);
    step_one(complementary,
             visible == PaletteMode::COMPLEMENTARY ||
                 second == PaletteMode::COMPLEMENTARY,
             speed);
    step_one(analogous,
             visible == PaletteMode::ANALOGOUS ||
                 second == PaletteMode::ANALOGOUS,
             speed);
    step_one(journey_cycle,
             visible == PaletteMode::JOURNEY || second == PaletteMode::JOURNEY,
             speed);
  }

  /**
   * @brief Display LUT of one cycle.
   * @tparam PaletteMode Enum with TRIADIC, COMPLEMENTARY, ANALOGOUS and JOURNEY.
   * @param mode Cycle to read.
   * @return That cycler's display table.
   */
  template <typename PaletteMode>
  HS_FLASH_MEMBER const BakedPalette &palette(PaletteMode mode) const {
    switch (mode) {
    case PaletteMode::TRIADIC:
      return triadic.palette();
    case PaletteMode::COMPLEMENTARY:
      return complementary.palette();
    case PaletteMode::ANALOGOUS:
      return analogous.palette();
    case PaletteMode::JOURNEY:
      return journey_cycle.palette();
    }
    HS_CHECK(false, "GeneratedPaletteBank::palette: unknown palette mode");
    return triadic.palette();
  }

  /**
   * @brief Updates cycle controls without moving the shared clock.
   * @param chroma Chroma control in [0, 1].
   * @param diversity Journey hue spread.
   * @param contrast Journey lightness span.
   */
  HS_FLASH_MEMBER void set_chroma(float chroma, float diversity = 1.0f,
                                  float contrast = 0.75f) {
    const PaletteCycleStyle style{std::nullopt, diversity, contrast};
    if (chroma != this->chroma || style != journey_style) {
      journey_style = style;
      const uint32_t target = journey_cycle.generated_clock().next_sequence - 1;
      defer_cycler(journey_cycle, target * HUE_STEP, style, chroma);
    }
    if (chroma == this->chroma)
      return;
    this->chroma = chroma;
    triadic.defer_generated_chroma(chroma);
    complementary.defer_generated_chroma(chroma);
    analogous.defer_generated_chroma(chroma);
  }

  /**
   * @brief Builds the palette for one step of a cycle.
   * @param hue In/out base hue, wheel steps; advanced by `HUE_STEP` unless
   *        @p sequence is 0.
   * @param sequence Provider sequence number.
   * @param style Endpoint generator settings.
   * @param chroma Chroma control in [0, 1].
   * @param out Receives the palette.
   */
  static void next_palette(uint32_t &hue, uint32_t sequence,
                           PaletteCycleStyle style, float chroma,
                           GenerativePalette &out) {
    if (sequence > 0)
      hue += HUE_STEP;
    out = style.endpoint(sequence, hue, chroma);
  }

private:
  static void step_one(PaletteCycler &cycler, bool visible, float speed) {
    if (visible)
      cycler.step(speed);
    else
      cycler.advance_without_display(speed);
  }

  template <PaletteHarmony Harmony>
  static void next(void *context, uint32_t sequence, GenerativePalette &out) {
    auto &bank = *static_cast<GeneratedPaletteBank *>(context);
    out = PaletteCycleStyle{Harmony}.endpoint(sequence, sequence * HUE_STEP,
                                              bank.chroma);
  }

  static void next_journey(void *context, uint32_t sequence,
                           GenerativePalette &out) {
    auto &bank = *static_cast<GeneratedPaletteBank *>(context);
    out =
        bank.journey_style.endpoint(sequence, sequence * HUE_STEP, bank.chroma);
  }

  PaletteCycler triadic;
  PaletteCycler complementary;
  PaletteCycler analogous;
  PaletteCycler journey_cycle;
  PaletteCycleStyle journey_style{};
  float chroma = PALETTE_DEFAULT_CHROMA;
};
