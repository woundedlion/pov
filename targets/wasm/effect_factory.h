/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

/**
 * @file effect_factory.h
 * @brief Per-(W,H) effect factory and resolution dispatch behind the WASM
 *        engine, free of emscripten types.
 */
#pragma once

#include "core/platform/constants.h"
#include "core/control/registry.h"
#include "targets/effects.h"
#include <array>
#include <iterator>
#include <string_view>
#include <vector>

namespace hs_wasm {

/** @brief One registration per HS_EFFECT_LIST entry, in list order. */
inline constexpr std::array<EffectRegistration, HS_EFFECT_COUNT>
    EFFECT_REGISTRATIONS = {{
#define HS_REGISTER_ENTRY(name) make_registration<name>(),
        HS_EFFECT_LIST(HS_REGISTER_ENTRY)
#undef HS_REGISTER_ENTRY
    }};
static_assert(registration_names_unique(EFFECT_REGISTRATIONS),
              "effect IDs and display names must be unique");

/**
 * @brief Builds a concrete factory table from the HS_EFFECT_LIST registrations.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @return Reference to the lazily-built, static per-(W,H) factory table.
 * @details The first call per resolution allocates and may grow WASM memory,
 * invalidating outstanding JavaScript typed-memory views.
 */
template <int W, int H> const std::vector<FactoryEntry> &get_factory() {
  static std::vector<FactoryEntry> table = []() {
    const auto &regs = EFFECT_REGISTRATIONS;
    std::vector<FactoryEntry> t(regs.size());
    for (size_t i = 0; i < regs.size(); ++i) {
      t[i].identity = regs[i].identity;
      get_fill_fn<W, H>(regs[i])(t[i]);
    }
    return t;
  }();
  return table;
}

/**
 * @brief Looks up a canonical ID or display name in the (W,H) factory.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param name Canonical machine ID or class/browser name to look up.
 * @return Pointer to the matching entry, or null if the class name or ID is
 *         unknown. The entry belongs to the static per-(W,H) table and stays
 *         valid for the module's lifetime.
 */
template <int W, int H>
const FactoryEntry *find_factory_entry(std::string_view name) {
  for (const auto &entry : get_factory<W, H>())
    if (entry.identity.matches(name))
      return &entry;
  return nullptr;
}

// Runtime resolutions mirror HS_RESOLUTIONS in core/control/registry.h.

/** @brief One HS_RESOLUTIONS row as runtime values. */
struct WasmResolution {
  int w; /**< Canvas width in pixels. */
  int h; /**< Canvas height in pixels. */
};

/** @brief HS_RESOLUTIONS rows, in macro order. */
inline constexpr WasmResolution WASM_RESOLUTIONS[] = {
#define X(W, H) {(W), (H)},
    HS_RESOLUTIONS(X)
#undef X
};
static_assert(std::size(WASM_RESOLUTIONS) > 0,
              "HS_RESOLUTIONS must carry a row to bootstrap on");

/**
 * @brief Invokes f.operator()<W,H>() for the single HS_RESOLUTIONS row
 *        matching the runtime (w,h).
 * @tparam F Type of the templated callable.
 * @param w Runtime canvas width in pixels to match against the row list.
 * @param h Runtime canvas height in pixels to match against the row list.
 * @param f A C++20 templated callable (e.g. `[]<int W, int H>(){...}`) run with
 *          the matching row's dimensions as compile-time template arguments.
 * @return true iff a row matched and f was invoked; false otherwise.
 */
template <typename F> inline bool dispatch_resolution(int w, int h, F &&f) {
#define X(W, H)                                                                \
  if (w == (W) && h == (H)) {                                                  \
    f.template operator()<(W), (H)>();                                         \
    return true;                                                               \
  }
  HS_RESOLUTIONS(X)
#undef X
  return false;
}

/**
 * @brief Visits a live effect if its factory type and resolution match.
 * @tparam EffectT Effect class template to match.
 * @tparam Callback Callable taking the concrete effect by reference.
 * @param effect Live effect or null.
 * @param entry Factory entry that created the effect, or null.
 * @param w Canvas width in pixels.
 * @param h Canvas height in pixels.
 * @param callback Invoked on a match.
 * @return True if the callback ran.
 */
template <template <int, int> class EffectT, typename Callback>
bool with_effect_type(Effect *effect, const FactoryEntry *entry, int w, int h,
                      Callback &&callback) {
  if (!effect || !entry)
    return false;
  bool invoked = false;
  dispatch_resolution(w, h, [&]<int W, int H>() {
    if (entry->type_key == effect_type_key<EffectT<W, H>>()) {
      callback(static_cast<EffectT<W, H> &>(*effect));
      invoked = true;
    }
  });
  return invoked;
}

/**
 * @brief Reports whether (w,h) is a resolution the factory can build.
 * @param w Candidate canvas width in pixels.
 * @param h Candidate canvas height in pixels.
 * @return true iff (w,h) is one of the HS_RESOLUTIONS rows.
 */
inline bool wasm_resolution_supported(double w, double h) {
  for (const auto &resolution : WASM_RESOLUTIONS)
    if (w == resolution.w && h == resolution.h)
      return true;
  return false;
}

} // namespace hs_wasm
