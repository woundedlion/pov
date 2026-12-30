/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Shared composed effect test fixtures. */

#include "core/math/mobius.h"
#include "core/pattern/types.h"
#include "core/vendor/FastNoiseLite.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "targets/effects.h"
#include "core/render/pullback/composed_effect.h"
#include "core/render/pullback/operators/table.h"
#include "tests/test_fixture.h"
#include "tests/composed_frame_fixture.h"
#include "tests/composed_effect/float_bits.h"
#include "tests/pixel_test_util.h"
#include "tests/test_harness.h"
#include "tests/shader_chain_fixture.h"
#include "tests/vec_test_util.h"

namespace hs_test::composed_chain_tests {
/** @brief Callback that leaves export comparisons unchanged. */
struct ExportNoop {
  /** @brief Accepts export callback arguments without changing state.
   * @tparam Args Callback argument types.
   */
  template <typename... Args> void operator()(Args &&...) const {}
};
} // namespace hs_test::composed_chain_tests

namespace hs_test::composed_effect_tests {

namespace In = Pullback::Interp;

/**
 * @brief Inverts tail padding while preserving value equality.
 * @tparam T Object type.
 * @tparam Owner Class declaring the last member.
 * @tparam M Member type.
 * @param object Copy to alter.
 * @param reference Source of the original bytes.
 * @param last Final data member.
 * @return Whether tail padding was present.
 */
template <typename T, typename Owner, typename M>
bool scramble_tail_padding(T &object, const T &reference, M Owner::*last) {
  auto *bytes = reinterpret_cast<unsigned char *>(&object);
  const auto *original = reinterpret_cast<const unsigned char *>(&reference);
  const size_t end = reinterpret_cast<const unsigned char *>(&(object.*last)) -
                     bytes + sizeof(M);
  HS_EXPECT_LT(end, sizeof(T));
  if (end >= sizeof(T))
    return false;
  for (size_t byte = end; byte < sizeof(T); ++byte)
    bytes[byte] = original[byte] ^ 0xff;
  HS_EXPECT_NE(std::memcmp(&object, &reference, sizeof(T)), 0);
  HS_EXPECT_TRUE(object == reference);
  return true;
}

/**
 * @brief Prepares and binds two modulation endpoints at specified phases.
 * @tparam Key Modulation resource key.
 * @tparam Owner Modulation resource owner.
 * @tparam Frame Composed frame type.
 * @param from Previous frame.
 * @param to Current frame.
 * @param config Modulation configuration shared by both frames.
 * @param previous Storage borrowed by the previous frame.
 * @param current Storage borrowed by the current frame.
 * @param phase_from Previous phase in turns.
 * @param phase_to Current phase in turns.
 */
template <Pullback::ResourceKey Key, typename Owner, typename Frame>
inline void bind_modulation_endpoints(
    Frame &from, Frame &to, const Pullback::Modulation::Config &config,
    Owner &previous, Owner &current, float phase_from, float phase_to) {
  auto clock = Pullback::Modulation::init(config);
  clock.phase.phase_turns = phase_from;
  previous.prepare(config, clock);
  clock.phase.phase_turns = phase_to;
  current.prepare(config, clock);
  from.params.template get<Key>().modulation = config;
  to.params.template get<Key>().modulation = config;
  from.resources.template get<Key>().modulation = &previous.prepared;
  to.resources.template get<Key>().modulation = &current.prepared;
}

/**
 * @brief Prepares the modulation reference at a column-time clock.
 * @tparam Owner Modulation resource owner.
 * @param owner Storage borrowed by the returned reference.
 * @param config Modulation configuration of the reference.
 * @param phase_from Previous phase in turns.
 * @param phase_to Current phase in turns.
 * @param fraction Column position between the endpoints, in [0, 1].
 * @return Resources prepared at the interpolated clock.
 */
template <typename Owner>
inline const auto &
prepare_column_reference(Owner &owner,
                         const Pullback::Modulation::Config &config,
                         float phase_from, float phase_to, float fraction) {
  auto clock = Pullback::Modulation::init(config);
  clock.phase.phase_turns =
      Spacetime::ClockInterval(phase_from, phase_to, 1.0f).sample(fraction);
  return owner.prepare(config, clock);
}

/** @brief Samples the direct noise reference at a sphere direction.
 * @param noise Seeded noise generator.
 * @param direction Direction before unit-sphere admission.
 * @param scale Spatial frequency.
 * @param offset Noise-space translation.
 * @return Scalar in [-1, 1]. */
inline float direct_noise_scalar(const FastNoiseLite &noise,
                                 const math::Vector &direction, float scale,
                                 const math::Vector &offset) {
  const auto q =
      Pattern::SphereDirection::admit(direction).value() * scale + offset;
  return hs::clamp(noise.GetNoiseSingle(q.x, q.y, q.z), -1.0f, 1.0f);
}

/** @brief Resets globals before a derived fixture constructs its members. */
struct FreshGlobals {
  /** @brief Resets globals. */
  FreshGlobals() { reset_globals(); }
};

/** @brief Allowed channel-code difference for document-render parity. */
#if defined(HS_TEST_FAST_MATH)
inline constexpr int DOCUMENT_CHANNEL_TOLERANCE = 2;
#else
inline constexpr int DOCUMENT_CHANNEL_TOLERANCE = 1;
#endif

/** @brief Warp resources whose display labels can collide. */
using CollidingWarpNames = Pullback::ComposedDetail::ResourceList<
    Pullback::ParameterResource<"outer_warp", Pullback::WaveShearParams,
                                Pullback::ResourceKind::WARP>,
    Pullback::ParameterResource<"inner_warp", Pullback::VectorNoiseParams,
                                Pullback::ResourceKind::WARP>>;

using effects_tests::SMALL_H;
using effects_tests::SMALL_W;

/** @brief Prepared-tuple index of RiverStones' colorize node. */
inline constexpr size_t RIVER_STONES_PALETTE =
    RiverStones<SMALL_W, SMALL_H>::RenderPipeline::NODE_COUNT - 4;

/** @brief Renders a probe and inspects its last retained frame.
 * @tparam FX Probe effect type.
 * @tparam Inspect Frame inspection callback type.
 * @param frames Number of frames to render.
 * @param inspect Callback receiving the current frame snapshot.
 * @return Displayed pixels. */
template <typename FX, typename Inspect = composed_chain_tests::ExportNoop>
inline std::vector<Pixel> render_probe(int frames, Inspect inspect = {}) {
  reset_globals();
  FX effect;
  effect.init();
  for (int frame = 0; frame < frames; ++frame) {
    draw_pinned_frame(effect, frame);
  }
  inspect(ComposedFrameWhiteBox::current_frame(effect));
  std::vector<Pixel> pixels;
  capture_frame<SMALL_W, SMALL_H>(effect, pixels);
  hs::clear_mock_time();
  return pixels;
}

/** @brief AshCloud specialization exposing projection coverage. */
using CoverageFixture = AshCloud<SMALL_W, SMALL_H>;
/** @brief CosmicEyeball specialization exposing displacement path tracking. */
using TrackedFixture = CosmicEyeball<SMALL_W, SMALL_H>;

/** @brief Runtime traits of a composed-effect specialization.
 * @tparam FX Composed-effect specialization.
 */
template <typename FX> struct TraitsOf {
  /** @brief Authored specification supplying the runtime traits. */
  using Spec = typename FX::Spec;
  /** @brief Palette harmony declared by the specification. */
  static constexpr PaletteHarmony HARMONY = Spec::HARMONY;
  /** @brief Brightness envelope derived from the effect stages. */
  static constexpr Pullback::Color::BrightnessEnvelope BRIGHTNESS =
      FX::Metadata::BRIGHTNESS;
  /** @brief Placement of surface displacement derived from the stages. */
  static constexpr Pullback::SurfacePlacement SURFACE_PLACEMENT =
      FX::Metadata::SURFACE_PLACEMENT;
};

/** @brief A hand-registered color slider and the field descriptor it writes. */
struct ColorSliderBinding {
  /** @brief Registered display label of the color control. */
  const char *slider;
  /** @brief Identifier of the parameter field written by the slider. */
  const char *field_id;
};

/** @brief Hand-registered color slider labels and the fields they write. */
constexpr ColorSliderBinding COLOR_SLIDER_BINDINGS[] = {
    {"Palette Chroma", "palette-chroma"},
    {"Palette Cycle Speed", "palette-cycle-speed"},
    {"Mapping Frequency", "mapping-frequency"},
    {"Mapping Phase", "mapping-phase"},
    {"Mapping Gap", "mapping-gap"},
    {"Phase Oscillation Depth", "phase-oscillation-depth"},
    {"Phase Oscillation Speed", "phase-oscillation-speed"},
    {"Brightness Bottom", "brightness-bottom"},
    {"Brightness Top", "brightness-top"},
    {"Opacity at Value 0", "value-opacity-low"},
    {"Opacity at Value 1", "value-opacity-high"}};

/** @brief Instance key, path tracking, source and form of an affine warp
 * stage.
 * @tparam Stage Stage policy to inspect.
 */
template <typename Stage> struct AffineStageTracking {
  static constexpr bool AFFINE = false; ///< Not an affine warp stage.
};
/** @brief An affine warp stage over a keyed warp provider.
 * @tparam B Pipeline binding.
 * @tparam Key Authored resource key.
 * @tparam Family Authored parameter family.
 * @tparam Track Whether the warp contributes displacement path length.
 * @tparam SourceKey Key of the sampled source the affine warp reads.
 * @tparam Form Affine operations compiled into the stage.
 */
template <typename B, Pullback::ResourceKey Key, typename Family, bool Track,
          Pullback::ResourceKey SourceKey, Pullback::AffineForm Form>
struct AffineStageTracking<Pullback::Stage::Warp<Pullback::Warp::AffineFrame<
    Pullback::WarpProvider<B, Key, Family, Track, SourceKey, Form>>>> {
  static constexpr bool AFFINE = true;                ///< An affine warp stage.
  static constexpr std::string_view KEY = Key.view(); ///< Instance key.
  static constexpr bool TRACK = Track;                ///< Tracks path length.
  static constexpr auto SOURCE_KEY = SourceKey;       ///< Source's key.
  static constexpr Pullback::AffineForm FORM = Form;  ///< Compiled parts.
};

/** @brief Pipeline leaves under the composed discovery binding.
 * @tparam FX Composed-effect specialization. */
template <typename FX>
using DiscoveryLeaves = Pullback::ComposedDetail::PipelineLeaves<
    typename FX::Spec::template Pipeline<
        Pullback::ComposedDetail::DiscoveryBinding>>;

/** @brief Visits the tracking traits of each compiled affine stage in order.
 * @tparam FX Composed-effect specialization.
 * @tparam Visit Callable templated on the tracking traits.
 * @param visit Callable invoked for each affine stage. */
template <typename FX, typename Visit>
constexpr void for_each_affine_stage(Visit &&visit) {
  using Leaves = DiscoveryLeaves<FX>;
  [&]<size_t... I>(std::index_sequence<I...>) {
    (
        [&]<typename Stage>() {
          using Tracking = AffineStageTracking<Stage>;
          if constexpr (Tracking::AFFINE)
            visit.template operator()<Tracking>();
        }.template operator()<typename Leaves::template StageAt<I>>(),
        ...);
  }(std::make_index_sequence<Leaves::STAGE_COUNT>{});
}

/** @brief Whether @p FX's affine stage keyed @p Key reads field @p id.
 * @return Whether the compiled stage reads the field. Defaults to true when
 *         no affine stage carries the key or the field is independent of form.
 * @tparam Key Authored resource key.
 * @tparam FX Composed-effect specialization.
 * @param id Identifier of the parameter field.
 */
template <typename FX, Pullback::ResourceKey Key>
constexpr bool affine_field_read(std::string_view id) {
  bool read = true;
  for_each_affine_stage<FX>([&]<typename Tracking>() {
    if (Tracking::KEY != Key.view())
      return;
    using Source = typename FX::Params::template Family<Tracking::SOURCE_KEY>;
    constexpr bool LATTICE = [] {
      if constexpr (std::is_void_v<Source>)
        return false;
      else
        return requires(const Source &source) { translation_lattice(source); };
    }();
    using Form = Pullback::AffineForm;
    const auto has = [](Form part) {
      return Pullback::Warp::includes(Tracking::FORM, part);
    };
    if (id == "speed")
      read = Tracking::FORM != Form::IDENTITY;
    else if (id == "rotation-rate")
      read = has(Form::ROTATES);
    else if (id == "translation-x" || id == "translation-y")
      read = has(Form::TRANSLATES);
    else if (id == "scale-x" || id == "scale-y" || id == "shear")
      read = has(Form::SCALES_SHEARS);
    else if (id == "repeat-cells")
      read = has(Form::TRANSLATES) || (Tracking::TRACK && LATTICE);
    else if (id == "lattice-period")
      read = has(Form::TRANSLATES) && !LATTICE;
  });
  return read;
}

/** @brief Whether @p FX opens a gated field's slider.
 * @tparam FX Composed-effect specialization.
 * @param gate Visibility gate of the slider.
 * @return Whether the effect opens the slider visibility gate.
 */
template <typename FX> constexpr bool gate_open(Pullback::FieldGate gate) {
  switch (gate) {
  case Pullback::FieldGate::ALWAYS:
  case Pullback::FieldGate::AFFINE_ROTATES:
  case Pullback::FieldGate::AFFINE_TRANSLATES:
  case Pullback::FieldGate::AFFINE_SCALES_SHEARS:
  case Pullback::FieldGate::AFFINE_REPEAT:
  case Pullback::FieldGate::AFFINE_FALLBACK_LATTICE:
    return true;
  case Pullback::FieldGate::OUTER_CAMERA:
    return FX::Metadata::OUTER_CAMERA;
  case Pullback::FieldGate::ANIMATED_PROJECTION:
    return FX::ANIMATED_PROJECTION;
  case Pullback::FieldGate::CENTRAL_MERIDIAN:
    return Pullback::uses_central_meridian(FX::Metadata::PROJECTION);
  case Pullback::FieldGate::SINGULARITY_FADE:
    return Pullback::uses_singularity_fade(FX::Metadata::PROJECTION);
  case Pullback::FieldGate::COORDINATE_SCALE:
    return Pullback::uses_coordinate_scale(FX::Metadata::PROJECTION);
  case Pullback::FieldGate::LAYOUT_SCROLL:
    return FX::Metadata::PROJECTION == Pullback::ProjectionKind::PEIRCE &&
           FX::Metadata::PROJECTION_LAYOUT_SCROLL;
  case Pullback::FieldGate::STANDARD_PARALLEL:
    return FX::Metadata::PROJECTION == Pullback::ProjectionKind::BONNE;
  case Pullback::FieldGate::AREA_CORRECTION:
    return Pullback::is_polyhedral_atlas(FX::Metadata::PROJECTION);
  }
  return false;
}

/** @brief The descriptor carrying @p id in a family's table, or null.
 * @param id Identifier of the parameter field.
 * @return Matching field descriptor, or null.
 * @tparam Family Authored parameter family.
 */
template <Pullback::HasFields Family>
inline const Pullback::Field<Family> *find_field(const char *id) {
  for (const auto &field : Family::FIELDS)
    if (std::string_view(field.id) == id)
      return &field;
  return nullptr;
}

/** @brief Whether @p FX registers a slider for a field of the @p Key
 * resource.
 * @tparam Field Field descriptor type.
 * @tparam Key Authored resource key.
 * @tparam FX Composed-effect specialization.
 * @param field Descriptor whose visibility is being checked.
 * @return Whether the effect registers a slider for the field.
 */
template <typename FX, Pullback::ResourceKey Key, typename Field>
constexpr bool field_open(const Field &field) {
  return gate_open<FX>(field.gate) && affine_field_read<FX, Key>(field.id);
}

/** @brief Visits named members outside a family's numeric field table.
 * @tparam Visit Member visitor.
 * @tparam Family Parameter family.
 * @tparam Others Additional copies of the same family.
 * @param visit Receives a member name and corresponding values.
 * @param family First family.
 * @param others Additional families. */
template <typename Visit, typename Family, typename... Others>
inline void visit_untabled_members(Visit &&visit, const Family &family,
                                   const Others &...others) {
  const auto member = [&](std::string_view name, auto pointer) {
    visit(name, family.*pointer, others.*pointer...);
  };
  if constexpr (std::is_base_of_v<Pullback::ColorParams, Family>) {
    member("palette-mapping", &Family::palette_mapping);
    member("mapping-gap-mode", &Family::mapping_gap_mode);
    member("mapping-gap-profile", &Family::mapping_gap_profile);
  }
  if constexpr (std::is_same_v<Family, Pullback::Color::AuthoredColorParams>) {
    member("phase-motion", &Family::phase_motion);
    member("palette-mode", &Family::palette_mode);
    member("palette-type", &Family::palette_type);
    member("palette-harmony", &Family::palette_harmony);
    member("palette-lightness-curve", &Family::palette_lightness_curve);
    member("palette-name", &Family::palette_name);
    member("palette-name-b", &Family::palette_name_b);
    member("brightness-envelope", &Family::brightness_envelope);
  }
  if constexpr (requires { Family::TOPOLOGY; })
    for (const auto &field : Family::TOPOLOGY)
      member(field.id, field.member);
  if constexpr (requires { typename Family::PlanarWeights; })
    member("source", &Family::source);
  if constexpr (requires { family.terms; })
    member("terms", &Family::terms);
  if constexpr (requires { family.modulation; })
    member("modulation", &Family::modulation);
  if constexpr (requires { family.burst_size; }) {
    member("burst-size", &Family::burst_size);
    member("random-center", &Family::random_center);
  }
}

/** @brief Compares one member: a float by bit pattern, a recipe by value.
 * @tparam Value Member type.
 * @param actual Observed member.
 * @param expected Reference member. */
template <typename Value>
inline void verify_member_equal(const Value &actual, const Value &expected) {
  if constexpr (std::is_same_v<Value, float>) {
    HS_EXPECT_EQ(bits(actual), bits(expected));
  } else if constexpr (requires {
                         actual.size();
                         actual.data();
                       }) {
    HS_EXPECT_EQ(actual.size(), expected.size());
    for (size_t i = 0; i < actual.size(); ++i)
      verify_member_equal(actual[i], expected[i]);
  } else if constexpr (requires {
                         actual.type;
                         actual.kind;
                         actual.amplitude;
                       }) {
    HS_EXPECT_EQ(actual.type, expected.type);
    HS_EXPECT_EQ(actual.kind, expected.kind);
    HS_EXPECT_EQ(actual.l, expected.l);
    HS_EXPECT_EQ(actual.m, expected.m);
    verify_member_equal(actual.amplitude, expected.amplitude);
    verify_member_equal(actual.phase, expected.phase);
  } else {
    HS_EXPECT_TRUE(actual == expected);
  }
}

/** @brief Compares all untabled members and bitwise-compares each tabled field.
 * @param actual Observed parameter family.
 * @param expected Reference parameter family.
 * @tparam Family Authored parameter family.
 */
template <Pullback::HasFields Family>
inline void verify_family_equal(const Family &actual, const Family &expected) {
  for (const auto &field : Family::FIELDS) {
    HS_CONTEXT(field.id);
    HS_EXPECT_EQ(bits(actual.*(field.member)), bits(expected.*(field.member)));
  }
  visit_untabled_members(
      [](std::string_view name, const auto &a, const auto &b) {
        HS_CONTEXT(name.data());
        verify_member_equal(a, b);
      },
      actual, expected);
}

/** @brief Compares a whole parameter set, family by family.
 * @details Tabled floats compare by bit pattern, modulation recipes by value.
 * @tparam Params Composed parameter block type.
 * @param actual Observed composed parameter set.
 * @param expected Reference composed parameter set.
 */
template <typename Params>
inline void verify_params_equal(const Params &actual, const Params &expected) {
  actual.visit([&]<typename Resource>(const auto &family) {
    const auto &other = expected.template get<Resource::KEY>();
    if constexpr (Pullback::HasFields<typename Resource::Family>)
      verify_family_equal(family, other);
  });
}

/**
 * @brief Moves every tabled field of a family to an in-range value that
 * differs from its captured value.
 * @param family Family to move.
 * @param captured Values each field must move off.
 * @details The midpoint, or the lower quartile where the midpoint is the
 * captured value.
 * @tparam Family Authored parameter family.
 */
template <Pullback::HasFields Family>
inline void move_off_captured(Family &family, const Family &captured) {
  for (const auto &field : Family::FIELDS) {
    float value = 0.5f * (field.min + field.max);
    if (bits(value) == bits(captured.*(field.member)))
      value = field.min + 0.25f * (field.max - field.min);
    family.*(field.member) = value;
    HS_EXPECT_NE(bits(value), bits(captured.*(field.member)));
  }
}

/**
 * @brief Checks that a restore refuses each field of one family out of range.
 * @param effect Effect under test.
 * @param captured An admissible snapshot each poisoned copy starts from.
 * @tparam FX Composed-effect specialization.
 * @tparam Resource Keyed parameter resource being checked.
 */
template <typename FX, typename Resource>
inline void
verify_family_rejection(FX &effect,
                        const typename FX::ParameterSnapshot &captured) {
  using Family = typename Resource::Family;
  HS_CONTEXT(Resource::KEY.text);
  for (const auto &field : Family::FIELDS) {
    HS_CONTEXT(field.id);
    const float span = field.max - field.min;
    const float poisons[] = {std::numeric_limits<float>::quiet_NaN(),
                             field.min - span - 1.0f, field.max + span + 1.0f};
    for (float poison : poisons) {
      typename FX::ParameterSnapshot snapshot = captured;
      snapshot.params.template get<Resource::KEY>().*(field.member) = poison;
      HS_EXPECT_FALSE(effect.restore_parameters(snapshot));
      verify_params_equal(effect.serialize_parameters().params,
                          captured.params);
    }
  }
}

/** @brief Expected projection selector size for an authored projection.
 * @tparam FX Composed-effect specialization.
 * @param id Topology field identifier.
 * @return Option count, or zero for an absent selector. */
template <typename FX>
constexpr int projection_selector_size(std::string_view id) {
  using Kind = Pullback::ProjectionKind;
  constexpr auto KIND = FX::Metadata::PROJECTION;
  if (!FX::Metadata::PROJECTION_TOPOLOGY)
    return 0;
  if (id == "frame")
    return FX::ANIMATED_PROJECTION ? 3 : 0;
  if (id == "layout") {
    if (KIND == Kind::PEIRCE)
      return 4;
    if (KIND == Kind::AIROCEAN || KIND == Kind::CUBED_SPHERE)
      return 2;
  }
  if (id == "hemisphere") {
    if (KIND == Kind::GNOMONIC || KIND == Kind::GNOMONIC_FOLDED)
      return 4;
    if (KIND == Kind::BONNE)
      return 2;
  }
  return 0;
}

/** @brief Resource fields register one control at their native storage address.
 * @tparam FX Composed-effect specialization.
 * @param effect Initialized composed effect.
 */
template <typename FX>
inline void check_resource_slider_registration(const FX &effect) {
  const auto &params = effect.getParameters();
  size_t expected = 0;
  const auto require_target = [&](const void *target, float low, float high,
                                  bool selector = false,
                                  bool readonly = false) {
    const ParamDef *found = nullptr;
    size_t matches = 0;
    for (const auto &entry : params)
      if (entry.target == target) {
        found = &entry;
        ++matches;
      }
    HS_EXPECT_EQ(matches, 1u);
    if (found) {
      HS_EXPECT_EQ(found->min, low);
      HS_EXPECT_EQ(found->max, high);
      HS_EXPECT_EQ(found->options != nullptr, selector);
      HS_EXPECT_TRUE(found->animated);
      HS_EXPECT_EQ(found->readonly, readonly);
    }
    ++expected;
    return found;
  };
  ComposedFrameWhiteBox::params(effect).visit([&]<typename Resource>(
                                                  const auto &family) {
    using Family = typename Resource::Family;
    for (const auto &field : Family::FIELDS) {
      if constexpr (Resource::KIND == Pullback::ResourceKind::COLOR) {
        constexpr bool AUTHORED_PALETTE =
            std::is_same_v<Family, Pullback::Color::AuthoredColorParams>;
        if (!AUTHORED_PALETTE && field.topology_gate.field &&
            ((field.topology_gate.values >>
              static_cast<unsigned>(FX::Metadata::BRIGHTNESS)) &
             1U) == 0)
          continue;
      }
      if constexpr (Resource::KIND != Pullback::ResourceKind::COLOR)
        if ((!field.name && !(Resource::KIND == Pullback::ResourceKind::WARP &&
                              std::string_view(field.id) == "speed")) ||
            !field_open<FX, Resource::KEY>(field))
          continue;
      const auto *found =
          require_target(&(family.*field.member), field.min, field.max);
      if constexpr (Resource::KIND == Pullback::ResourceKind::COLOR)
        for (const auto &binding : COLOR_SLIDER_BINDINGS)
          if (std::string_view(field.id) == binding.field_id) {
            HS_CONTEXT(binding.slider);
            HS_EXPECT_TRUE(params.find(binding.slider) == found);
          }
    }
    if constexpr (Resource::KIND != Pullback::ResourceKind::COLOR &&
                  requires { Family::TOPOLOGY; })
      for (const auto &field : Family::TOPOLOGY) {
        int options = field.value_count;
        if constexpr (Resource::KIND == Pullback::ResourceKind::PROJECTION) {
          options = projection_selector_size<FX>(field.id);
          if (!options)
            continue;
        }
        const auto *found =
            require_target(&(family.*field.member), 0.0f,
                           static_cast<float>(options - 1), true);
        if (found)
          HS_EXPECT_EQ(found->option_count, options);
      }
    if constexpr (Resource::KIND == Pullback::ResourceKind::COLOR) {
      constexpr int MAPPING_COUNT = static_cast<int>(
          std::size(Pullback::Interp::Op::PALETTE_MAPPING_IDS));
      const auto *mapping = require_target(&family.palette_mapping, 0.0f,
                                           float(MAPPING_COUNT - 1), true);
      if (mapping) {
        HS_EXPECT_EQ(mapping->option_count, MAPPING_COUNT);
        HS_EXPECT_TRUE(mapping->export_options != nullptr);
      }
      require_target(
          &family.mapping_gap_mode, 0.0f,
          static_cast<float>(std::size(Pullback::Color::GAP_MODE_IDS) - 1),
          true);
      require_target(
          &family.mapping_gap_profile, 0.0f,
          static_cast<float>(std::size(Pullback::Color::GAP_PROFILE_IDS) - 1),
          true);
      if constexpr (std::is_same_v<Family,
                                   Pullback::Color::AuthoredColorParams>) {
        require_target(&family.phase_motion, 0.0f,
                       static_cast<float>(
                           std::size(Pullback::Color::PHASE_MOTION_IDS) - 1),
                       true);
        require_target(&family.palette_mode, 0.0f,
                       static_cast<float>(
                           std::size(Pullback::Color::PALETTE_MODE_IDS) - 1),
                       true);
        require_target(
            &family.palette_type, 0.0f,
            static_cast<float>(std::size(AUTHORED_PALETTE_TYPE_IDS) - 1), true);
        require_target(
            &family.palette_harmony, 0.0f,
            static_cast<float>(std::size(AUTHORED_PALETTE_HARMONY_IDS) - 1),
            true);
        require_target(&family.palette_lightness_curve, 0.0f,
                       static_cast<float>(
                           std::size(AUTHORED_PALETTE_LIGHTNESS_CURVE_IDS) - 1),
                       true);
        require_target(
            &family.palette_name, 0.0f,
            static_cast<float>(std::size(AUTHORED_PALETTE_NAME_IDS) - 1), true);
        require_target(
            &family.palette_name_b, 0.0f,
            static_cast<float>(std::size(AUTHORED_PALETTE_NAME_IDS) - 1), true);
        require_target(
            &family.brightness_envelope, 0.0f,
            static_cast<float>(
                std::size(Pullback::Color::BRIGHTNESS_ENVELOPE_IDS) - 1),
            true);
      }
    }
    if constexpr (requires(Family &value) {
                    Family::EXTRA_SCHEMA;
                    value.extra_address(size_t{});
                  })
      for (size_t index = 0; index < Family::EXTRA_SCHEMA.size(); ++index) {
        const auto &field = Family::EXTRA_SCHEMA[index];
        require_target(const_cast<Family &>(family).extra_address(index),
                       field.enum_count ? 0.0f : field.min,
                       field.enum_count ? float(field.enum_count - 1)
                                        : field.max,
                       field.enum_count != 0);
      }
    if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION) {
      const auto &config = family.modulation;
      if constexpr (Family::DYNAMIC) {
        auto &live = const_cast<ColorModulation::Config &>(config);
        for (size_t index = 0;
             index < Pullback::Modulation::Controls::EXTRA_SCHEMA.size();
             ++index) {
          const auto &field =
              Pullback::Modulation::Controls::EXTRA_SCHEMA[index];
          const auto *target =
              Pullback::Modulation::Controls::address(live, index);
          int count = field.enum_count;
          if (target == &config.source) {
            count = 0;
            for (int i = 0; i < field.enum_count; ++i)
              if (FX::modulation_source_available(
                      static_cast<Pattern::SourceKind>(i)))
                ++count;
          }
          const auto *found = require_target(
              target, count ? 0.0f : field.min,
              count ? float(count - 1) : field.max, count != 0,
              !Pullback::Modulation::Controls::active(config, index));
          if (found && target == &config.source) {
            HS_EXPECT_EQ(found->option_count, count);
            for (int i = 0; i < found->option_count; ++i)
              HS_EXPECT_TRUE(FX::modulation_source_available(
                  static_cast<Pattern::SourceKind>(i)));
          }
        }
        return;
      }

      const bool unit = ColorModulation::unit_mechanic(config.mechanic.kind);
      require_target(&config.mechanic.amount,
                     unit ? 0.0f : -Pullback::Modulation::MAX_HUE_AMOUNT,
                     unit ? 1.0f : Pullback::Modulation::MAX_HUE_AMOUNT);
      const float axial_max =
          config.evaluation == Pattern::Evaluation::BAKED_CUBE
              ? Pattern::MAX_BAKED_AXIAL_FREQUENCY
              : Pattern::MAX_AXIAL_FREQUENCY;
      switch (config.source) {
      case Pattern::SourceKind::NOISE:
        require_target(&config.noise.scale, Pattern::MIN_NOISE_SCALE,
                       config.evaluation == Pattern::Evaluation::BAKED_CUBE
                           ? Pattern::MAX_BAKED_NOISE_SCALE
                           : Pattern::MAX_NOISE_SCALE);
        require_target(&config.noise.speed, -Pattern::MAX_NOISE_SPEED,
                       Pattern::MAX_NOISE_SPEED);
        break;
      case Pattern::SourceKind::DIRECTIONAL_SINE:
        require_target(&config.sine.frequency, 0.0f, axial_max);
        require_target(&config.sine.speed, -Pattern::MAX_ANALYTIC_SPEED,
                       Pattern::MAX_ANALYTIC_SPEED);
        break;
      case Pattern::SourceKind::SPHERE_INTERFERENCE:
        require_target(&config.interference.frequency, 0.0f, axial_max);
        require_target(&config.interference.speed, -Pattern::MAX_ANALYTIC_SPEED,
                       Pattern::MAX_ANALYTIC_SPEED);
        break;
      case Pattern::SourceKind::SPHERE_SMOOTH_GRID:
        require_target(&config.grid.frequency, 0.0f, axial_max);
        require_target(&config.grid.speed, -Pattern::MAX_ANALYTIC_SPEED,
                       Pattern::MAX_ANALYTIC_SPEED);
        break;
      case Pattern::SourceKind::DISPLACEMENT:
        break;
      }
    }
  });
  HS_EXPECT_EQ(params.size(), expected);
  HS_EXPECT_EQ(params.size(), params.capacity());
}

/** @brief Pins the registered controls of one specialization.
 * @tparam E Composed effect template.
 * @param name Effect name. */
template <template <int, int> class E>
inline void check_slider_registration(const char *name) {
  using FX = E<SMALL_W, SMALL_H>;
  HS_CONTEXT(name);

  reset_globals();
  FX effect;
  effect.init();
  for (const auto &slider : effect.getParameters())
    HS_EXPECT_TRUE(slider.name != nullptr);

  check_resource_slider_registration(effect);
}

/**
 * @brief Pins the schema-versioned snapshot contract of one specialization.
 * @tparam E Composed effect class template.
 * @param name Effect name, for the failure context.
 * @details Covers the round trip, adoption of a whole moved parameter set, and
 * the rejections: an older and a newer schema version, a non-finite field,
 * an out-of-range numeric field, and invalid topology or palette
 * selectors. Every rejection preserves the captured parameters.
 */
template <template <int, int> class E>
inline void check_snapshot_contract(const char *name) {
  using FX = E<SMALL_W, SMALL_H>;
  HS_CONTEXT(name);

  reset_globals();
  FX effect;
  effect.init();

  const typename FX::ParameterSnapshot captured = effect.serialize_parameters();
  HS_EXPECT_EQ(captured.schema_version, FX::PARAMETER_SCHEMA_VERSION);
  HS_EXPECT_TRUE(FX::valid_params(captured.params));
  verify_params_equal(captured.params, FX::initial_params());
  HS_EXPECT_TRUE(effect.restore_parameters(captured));
  verify_params_equal(effect.serialize_parameters().params, captured.params);

  // Every family the parameter set names has to make the crossing, so the whole
  // set moves off its authored values at once.
  typename FX::ParameterSnapshot moved = captured;
  moved.params.visit([&]<typename Resource>(auto &family) {
    if constexpr (Pullback::HasFields<typename Resource::Family>)
      move_off_captured(family, captured.params.template get<Resource::KEY>());
    if constexpr (std::is_same_v<typename Resource::Family,
                                 Pullback::Transfer::FragmentCoordinateParams>)
      family.repeats = roundf(family.repeats);
    if constexpr (requires { family.terms; })
      family.terms[0].amplitude =
          family.terms[0].amplitude == 0.125f ? 0.25f : 0.125f;
    if constexpr (std::is_same_v<typename Resource::Family,
                                 Pullback::Color::AuthoredColorParams>)
      family.palette_mode =
          static_cast<uint8_t>((family.palette_mode + 1) %
                               std::size(Pullback::Color::PALETTE_MODE_IDS));
  });
  constexpr size_t MAPPINGS =
      std::size(Pullback::Interp::Op::PALETTE_MAPPING_IDS);
  moved.params.template get<"color">().palette_mapping =
      static_cast<Pullback::Color::PaletteMapping>(
          (static_cast<uint8_t>(
               captured.params.template get<"color">().palette_mapping) +
           1) %
          MAPPINGS);
  moved.params.visit([&]<typename Resource>(auto &family) {
    if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION) {
      auto &config = family.modulation;
      config.mechanic.amount = config.mechanic.amount == 0.0f ? 0.5f : 0.0f;
      if (config.source == Pattern::SourceKind::NOISE) {
        config.noise.scale = config.noise.scale == 1.0f ? 2.0f : 1.0f;
        config.noise.speed = config.noise.speed == 0.0f ? -0.0001f : 0.0f;
      }
    }
  });
  HS_EXPECT_TRUE(effect.restore_parameters(moved));
  verify_params_equal(effect.serialize_parameters().params, moved.params);
  HS_EXPECT_TRUE(effect.restore_parameters(captured));

  for (const uint32_t version :
       {FX::PARAMETER_SCHEMA_VERSION - 1, FX::PARAMETER_SCHEMA_VERSION + 1}) {
    HS_CONTEXT("schema version", static_cast<int>(version));
    typename FX::ParameterSnapshot other = captured;
    other.schema_version = version;
    HS_EXPECT_FALSE(effect.restore_parameters(other));
    verify_params_equal(effect.serialize_parameters().params, captured.params);
  }

  captured.params.visit([&]<typename Resource>(const auto &) {
    using Family = typename Resource::Family;
    if constexpr (Pullback::HasFields<Family>)
      verify_family_rejection<FX, Resource>(effect, captured);
    if constexpr (requires { Family::TOPOLOGY; }) {
      HS_CONTEXT(Resource::KEY.text);
      for (const auto &field : Family::TOPOLOGY) {
        HS_CONTEXT(field.id);
        typename FX::ParameterSnapshot invalid = captured;
        invalid.params.template get<Resource::KEY>().*(field.member) =
            field.value_count;
        HS_EXPECT_FALSE(effect.restore_parameters(invalid));
        verify_params_equal(effect.serialize_parameters().params,
                            captured.params);
      }
    }
    if constexpr (Resource::KIND == Pullback::ResourceKind::MODULATION) {
      typename FX::ParameterSnapshot invalid = captured;
      invalid.params.template get<Resource::KEY>().modulation.mechanic.amount =
          std::numeric_limits<float>::quiet_NaN();
      HS_EXPECT_FALSE(effect.restore_parameters(invalid));
      verify_params_equal(effect.serialize_parameters().params,
                          captured.params);
    }
  });

  typename FX::ParameterSnapshot mapping = captured;
  mapping.params.template get<"color">().palette_mapping =
      static_cast<Pullback::Color::PaletteMapping>(MAPPINGS);
  HS_EXPECT_FALSE(effect.restore_parameters(mapping));
  verify_params_equal(effect.serialize_parameters().params, captured.params);
}

/**
 * @brief Pins the preset choreography the base wires up in init().
 * @tparam E Composed effect class template.
 * @param name Effect name, for the failure context.
 * @details Every authored preset has to be reachable, admissible under the
 * effect's own validator, and adopted whole by a manual selection — the snap
 * path adopt_params() owns.
 */
template <template <int, int> class E>
inline void check_preset_choreography(const char *name) {
  using FX = E<SMALL_W, SMALL_H>;
  HS_CONTEXT(name);

  for (size_t index = 0; index < FX::PRESET_IDS.size(); ++index)
    HS_EXPECT_GT(FX::preset_dwell(index),
                 Segue::Preset::frames(FX::preset_departure(index)));
  HS_EXPECT_GT(FX::PRESET_IDS.size(), size_t{0});
  HS_EXPECT_TRUE(FX::valid_params(FX::initial_params()));

  reset_globals();
  FX effect;
  effect.init();
  HS_EXPECT_EQ(effect.getPresetCount(), FX::PRESET_IDS.size());
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});

  for (size_t index = 0; index < FX::PRESET_IDS.size(); ++index) {
    HS_CONTEXT("preset", static_cast<int>(index));
    HS_EXPECT_FALSE(FX::PRESET_IDS[index].empty());
    for (size_t earlier = 0; earlier < index; ++earlier)
      HS_EXPECT_TRUE(FX::PRESET_IDS[index] != FX::PRESET_IDS[earlier]);
    HS_EXPECT_TRUE(FX::valid_params(FX::test_preset_params(index)));

    HS_EXPECT_TRUE(effect.selectPreset(index));
    HS_EXPECT_EQ(effect.getPresetIndex(), index);
    verify_params_equal(effect.serialize_parameters().params,
                        FX::test_preset_params(index));
  }
  HS_EXPECT_FALSE(effect.selectPreset(FX::PRESET_IDS.size()));
}

/**
 * @brief Pins the parameter interpolation a preset crossfade runs on.
 * @tparam E Composed effect class template.
 * @param name Effect name, for the failure context.
 * @details Both endpoints must come back exactly, except that a modulation
 * topology change takes the target at progress 0, and no sample in between may
 * leave the ranges the snapshot validator enforces.
 */
template <template <int, int> class E>
inline void check_preset_interpolation(const char *name) {
  using FX = E<SMALL_W, SMALL_H>;
  using Params = typename FX::Params;
  HS_CONTEXT(name);

  constexpr float PROGRESS[] = {0.0f, 0.25f, 0.5f, 0.75f, 1.0f};
  for (size_t from = 0; from < FX::PRESET_IDS.size(); ++from) {
    for (size_t to = 0; to < FX::PRESET_IDS.size(); ++to) {
      HS_CONTEXT("preset pair", static_cast<int>(from), static_cast<int>(to));
      const Params a = FX::test_preset_params(from);
      Params b = FX::test_preset_params(to);
      if constexpr (FX::PRESET_IDS.size() == 1) {
        b.template get<"color">().opacity_low =
            a.template get<"color">().opacity_low == 0.0f ? 1.0f : 0.0f;
        HS_EXPECT_NEAR(Pullback::interpolate(a, b, 0.5f)
                           .template get<"color">()
                           .opacity_low,
                       0.5f * (a.template get<"color">().opacity_low +
                               b.template get<"color">().opacity_low),
                       1e-6f);
      }
      for (float progress : PROGRESS)
        HS_EXPECT_TRUE(FX::valid_params(Pullback::interpolate(a, b, progress)));
      // A modulation recipe takes the target topology at once.
      Params start = a;
      start.visit([&]<typename Resource>(auto &family) {
        if constexpr (requires { family.modulation; }) {
          const auto &target = b.template get<Resource::KEY>().modulation;
          if (!Pullback::Modulation::same_topology(family.modulation, target))
            family.modulation = target;
        }
      });
      verify_params_equal(Pullback::interpolate(a, b, 0.0f), start);
      verify_params_equal(Pullback::interpolate(a, b, 1.0f), b);
    }
  }
}
} // namespace hs_test::composed_effect_tests
