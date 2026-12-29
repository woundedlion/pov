/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <string_view>
#include <type_traits>
#include <variant>
#include "core/math/noise_field.h"
#include "core/render/pullback/composed_descriptors.h"
#include "core/render/pullback/composed_planar.h"
#include "core/render/pullback/runtime_seeds.h"
#include "core/render/pullback/stationary_cubic_noise.h"
#include "core/render/spacetime.h"

/** @file composed_clocks.h
 * @brief `ComposedClocks`, the per-resource clocks of a composed effect.
 */

namespace Pullback {

/**
 * @brief Per-resource phase clocks, rotation walks, burst ripples, noise
 *        generators and chamber noise caches of one composed effect.
 * @details Clocks live in this object; the arena-owned per-resource state is
 * `Storage`, held by the runtime State and bound by seed().
 * @tparam Traits The effect's `ComposedTraits`.
 * @tparam Runtime Effect providing the authored stationary-noise resources.
 */
template <typename Traits, typename Runtime> class ComposedClocks {
  using Params = typename Traits::Params;
  using FrameState = typename Traits::FrameState;
  using SpecT = typename Traits::Spec;
  using ProjectedNoiseBinding = Source::PlanarDetail::FamilyBinding<
      Source::PlanarFamily::PROJECTED_NOISE>;
  static constexpr bool AUTHORED_TOPOLOGY = Traits::AUTHORED_TOPOLOGY;

  template <typename Effect, typename Resource>
  static consteval std::string_view instance_label() {
    return AUTHORED_TOPOLOGY
               ? Effect::authored_instance_label(Resource::KEY.view())
               : Resource::KEY.view();
  }

  template <typename Resource> static consteval size_t resource_index() {
    constexpr auto keys =
        []<typename... R>(ComposedDetail::ResourceList<R...>) {
          return std::array{R::KEY.view()...};
        }(typename Params::ResourceTypes{});
    return std::find(keys.begin(), keys.end(), Resource::KEY.view()) -
           keys.begin();
  }

  using Morph = Source::EndpointMorph<Params>;

  static const Morph *covering_morph(const Morph *morph,
                                     const Morph *retained) {
    return retained && morph && !morph->from && !morph->snapped ? retained
                                                                : morph;
  }

  template <typename Resource>
  static const Modulation::Config &
  modulation_recipe(const Modulation::Config &live, const FrameState &frame,
                    const FrameState *retained) {
    if constexpr (Resource::Family::SPATIAL_OR_PATH &&
                  requires { frame.source_morph; }) {
      const auto *morph = covering_morph(
          &frame.source_morph, retained ? &retained->source_morph : nullptr);
      return morph->template spatial_config<Resource>(live);
    }
    return live;
  }

public:
  /** @brief Resource state, including the selected persistent tables. */
  template <typename Resource, bool Cubic>
  struct ResourceState
      : ComposedDetail::ResourceNoise<Resource>,
        std::conditional_t<Cubic, Modulation::StationaryCubicNoise,
                           std::monostate>,
        ComposedDetail::ResourcePhaseNoiseCache<
            Resource,
            std::conditional_t<ComposedDetail::RESOURCE_DIRECT_NOISE<Resource>,
                               typename Traits::NoiseChart, void>>,
        ComposedDetail::ResourceRippleRadialTable<
            Resource, SpecT::RIPPLE_RADIAL_TABLE &&
                          std::is_same_v<typename Resource::Family,
                                         SphereAnimation::BurstRippleParams>> {
  };

  /// Resource state with its selected stationary-noise storage.
  template <typename Resource>
  using Owned =
      ResourceState<Resource,
                    Runtime::template stationary_noise_resource<Resource>()>;
  /// Arena-owned per-resource state.
  using Storage =
      ComposedDetail::ResourceStorage<Owned, typename Params::ResourceTypes>;

  /** @brief Candidate layout with every eligible table through one resource. */
  template <typename Last> struct Through {
    /// Resource state in the candidate layout ending at Last.
    template <typename Resource>
    using Layer =
        ResourceState<Resource,
                      Runtime::template authored_stationary_noise<Resource>() &&
                          resource_index<Resource>() <= resource_index<Last>()>;
    /// Arena layout of the candidate resource states.
    using Storage =
        ComposedDetail::ResourceStorage<Layer, typename Params::ResourceTypes>;
  };

  /** @brief Binds the effect's live parameters.
   * @param params Parameter set the clocks read for their lifetime. */
  HS_HOT_INLINE explicit ComposedClocks(const Params &params)
      : params(&params) {}

  /** @brief Clock storage of one resource.
   * @tparam Key Resource key; must exist.
   * @return Mutable clock state. */
  template <ResourceKey Key> auto &get() { return clocks.template get<Key>(); }

  /** @brief Captures clocks and burst schedulers for a moving endpoint.
   * @param source Current resource clocks.
   * @param drawn Last drawn frame, before the timeline stepped the lens. */
  HS_FLASH_MEMBER void capture_circle(const ComposedClocks &source,
                                      const FrameState &drawn) {
    clocks = source.clocks;
    params->visit([&]<typename Resource>(const auto &) {
      if constexpr (std::is_same_v<typename Resource::Family,
                                   SphereAnimation::BurstRippleParams>)
        owned->template get<Resource::KEY>().ripples =
            source.owned->template get<Resource::KEY>().ripples;
      else if constexpr (std::is_same_v<typename Resource::Family,
                                        Lens::MobiusGeneratorParams>) {
        auto &lens = clocks.template get<Resource::KEY>();
        const auto &last = drawn.resources.template get<Resource::KEY>();
        lens.angle = last.angle;
        lens.magnitude = last.magnitude;
      }
    });
  }

  /**
   * @brief Binds the arena-owned per-resource state and seeds rotation
   *        walks, ripple schedulers and noise generators from each
   *        resource's instance identity.
   * @tparam Effect Supplies `WARP_NOISE_SEED`, `SOURCE_NOISE_SEED`,
   *         `SURFACE_NOISE_SEED` and `authored_instance_label`.
   * @param storage Arena-owned per-resource state.
   */
  template <typename Effect>
  HS_O3_FN HS_HOT_INLINE void seed(Storage &storage) {
    owned = &storage;
    params->visit([&]<typename Resource>(const auto &) {
      if constexpr (Runtime::template stationary_noise_resource<Resource>()) {
        auto &state = owned->template get<Resource::KEY>();
        const auto &config = params->template get<Resource::KEY>().modulation;
        if (Modulation::StationaryCubicNoise::supports(config)) {
          state.modulation_resources.prepare(config, Modulation::init(config));
          state.bind(state.modulation_resources.prepared, nullptr);
        }
      }
      if constexpr (Resource::KIND == ResourceKind::ROTATION) {
        constexpr auto INSTANCE = instance_label<Effect, Resource>();
        constexpr uint32_t SEED = instance_hash(
            INSTANCE, SphereAnimation::RotationParams::OPERATOR_ID);
        SphereAnimation::init_walk(
            clocks.template get<Resource::KEY>().rotation_walk,
            static_cast<int32_t>(SEED));
      }
      if constexpr (std::is_same_v<typename Resource::Family,
                                   SphereAnimation::BurstRippleParams>) {
        constexpr auto INSTANCE = instance_label<Effect, Resource>();
        owned->template get<Resource::KEY>().ripples.seed = instance_hash(
            INSTANCE, SphereAnimation::BurstRippleParams::OPERATOR_ID);
      }
      if constexpr (ComposedDetail::RESOURCE_NOISE<Resource>) {
        constexpr int32_t SEED = Resource::KIND == ResourceKind::WARP
                                     ? Effect::WARP_NOISE_SEED
                                 : Resource::KIND == ResourceKind::SOURCE
                                     ? Effect::SOURCE_NOISE_SEED
                                     : Effect::SURFACE_NOISE_SEED;
        constexpr int32_t INSTANCE_SEED = [] {
          if constexpr (AUTHORED_TOPOLOGY) {
            constexpr auto OPERATOR =
                ComposedDetail::noise_operator_id<typename Resource::Family>();
            static_assert(
                !OPERATOR.empty(),
                "authored noise resource requires a catalog operator identity");
            return static_cast<int32_t>(instance_hash(
                Effect::authored_instance_label(Resource::KEY.view()),
                OPERATOR));
          } else if constexpr (Resource::KEY.view() ==
                               ProjectedNoiseBinding::KEY.view()) {
            return SEED;
          } else if constexpr (ComposedDetail::fixed_noise_qualified<Resource>(
                                   typename Params::ResourceTypes{})) {
            constexpr uint32_t HASH = fnv1a(Resource::KEY.view());
            return static_cast<int32_t>(static_cast<uint32_t>(SEED) ^ HASH);
          } else {
            return SEED;
          }
        }();
        Pullback::init_effect_noise(owned->template get<Resource::KEY>().noise,
                                    INSTANCE_SEED);
      }
    });
  }

  /**
   * @brief Steps every phase clock the effect's parameter families define.
   * @details Each clock is compiled in only when its field exists. Affine
   * rotations accumulate independently for each affine warp.
   * @param morph Active source transition, or null.
   * @param retained Retained transition covering the final interval, or null.
   */
  HS_O3_FN HS_HOT_INLINE void advance(const Morph *morph = nullptr,
                                      const Morph *retained = nullptr) {
    morph = covering_morph(morph, retained);
    params->visit([&]<typename Resource>(const auto &family) HS_HOT_INLINE {
      auto &clock = clocks.template get<Resource::KEY>();
      if constexpr (Resource::KIND == ResourceKind::ROTATION) {
        SphereAnimation::advance_walk(clock.rotation_walk, family.wander,
                                      family.spin_speed);
        clock.wander = clock.rotation_walk.wander;
        clock.spin_phase = clock.rotation_walk.spin_phase;
        clock.conjugate = SphereAnimation::spin_wander_conjugate(
            clock.spin_phase, clock.wander);
      } else if constexpr (Resource::KIND == ResourceKind::SOURCE) {
        Pattern::advance_clocks(family, clock.primary, clock.secondary,
                                clock.angle);
        if constexpr (requires { family.noise_time_rate; })
          clock.noise_time =
              Pattern::advance_noise_phase(clock.noise_time, family);
      } else if constexpr (Resource::KIND == ResourceKind::SURFACE) {
        if constexpr (std::is_same_v<typename Resource::Family,
                                     SphereAnimation::BurstRippleParams>)
          SphereAnimation::advance_ripple(
              owned->template get<Resource::KEY>().ripples, family);
        else if constexpr (std::is_same_v<typename Resource::Family,
                                          PeriodicRippleParams>)
          Surface::advance_ripple_phase(clock.phase, family);
        else if constexpr (constexpr float PERIOD = Surface::phase_period<
                               typename Resource::Family>();
                           PERIOD != 1.0f) {
          if constexpr (requires { family.drift; })
            clock.phase =
                Surface::advance_field_phase(clock.phase, family.drift, PERIOD);
          else
            clock.phase =
                Surface::advance_field_phase(clock.phase, family.speed, PERIOD);
        } else
          clock.phase = math::wrap_t(clock.phase + family.speed);
      } else if constexpr (Resource::KIND == ResourceKind::TWIST) {
        Lens::advance_twist(clock, family);
      } else if constexpr (Resource::KIND == ResourceKind::MODULATION) {
        const auto &config =
            morph ? morph->template spatial_config<Resource>(family.modulation)
                  : family.modulation;
        Modulation::advance(clock.modulation_clock, config);
      } else if constexpr (Resource::KIND == ResourceKind::WARP) {
        if constexpr (std::is_base_of_v<AffineParams,
                                        typename Resource::Family>)
          Warp::advance_affine_rotation(clock.rotation, family);
        clock.phase = math::wrap_t(clock.phase + family.speed);
      }
    });
  }

  /** @brief Advances a moving Circle source with the timeline's lens phases.
   * @param live Clocks stepped by the current frame's timeline. */
  HS_HOT_INLINE void advance_circle(const ComposedClocks &live) {
    advance();
    params->visit([&]<typename Resource>(const auto &) {
      if constexpr (std::is_same_v<typename Resource::Family,
                                   Lens::MobiusGeneratorParams>)
        clocks.template get<Resource::KEY>() =
            live.clocks.template get<Resource::KEY>();
    });
  }

  /**
   * @brief Writes each resource's frame view: clocks, ripples and radial
   *        tables, noise generators, modulation sources and chamber noise.
   * @param frame Frame whose `params`, `resources` and
   *        `projection_conjugate` are already set.
   * @param retained Previous frame whose immutable views may be reused, or null.
   */
  HS_O3_FN HS_HOT_INLINE void prepare_views(FrameState &frame,
                                            const FrameState *retained) {
    params->visit([&]<typename Resource>(const auto &) {
      auto &resource = frame.resources.template get<Resource::KEY>();
      if constexpr (std::is_same_v<typename Resource::Family,
                                   SphereAnimation::BurstRippleParams>) {
        auto &state = owned->template get<Resource::KEY>();
        static_cast<SphereAnimation::RippleState &>(resource) = state.ripples;
        if (frame.params.template get<Resource::KEY>().random_center) {
          state.centers.prepare(state.ripples);
          resource.centers = &state.centers;
        }
        if constexpr (SpecT::RIPPLE_RADIAL_TABLE) {
          SphereAnimation::prepare_radial_tables(
              frame.params.template get<Resource::KEY>(), state.ripples,
              state.radial_tables, true);
          resource.radial_tables = &state.radial_tables;
        }
      } else
        static_cast<ComposedDetail::ResourceClock<Resource> &>(resource) =
            clocks.template get<Resource::KEY>();
      if constexpr (ComposedDetail::RESOURCE_NOISE<Resource>)
        resource.noise = &owned->template get<Resource::KEY>().noise;
      if constexpr (Resource::KIND == ResourceKind::MODULATION) {
        const auto &live = params->template get<Resource::KEY>().modulation;
        const auto &config = modulation_recipe<Resource>(live, frame, retained);
        auto &clock = clocks.template get<Resource::KEY>().modulation_clock;
        Modulation::synchronize(clock, config);
        resource.modulation_clock = clock;
        if constexpr (Resource::Family::DYNAMIC ||
                      Resource::Family::SOURCE !=
                          Pattern::SourceKind::DISPLACEMENT) {
          auto &state = owned->template get<Resource::KEY>();
          if constexpr (SpecT::VISIBLE_CUBE)
            resource.modulation = &Modulation::prepare_visible(
                state.modulation_resources, config, clock);
          else
            resource.modulation =
                &state.modulation_resources.prepare(config, clock);
          if constexpr (Runtime::template stationary_noise_resource<Resource>())
            state.bind(state.modulation_resources.prepared,
                       retained
                           ? retained->resources.template get<Resource::KEY>()
                                 .modulation
                           : nullptr);
        }
        resource.previous_modulation = resource.modulation;
        if constexpr (Traits::PHASE_NOISE_CACHE &&
                      ComposedDetail::RESOURCE_DIRECT_NOISE<Resource>) {
          constexpr bool CUBIC =
              Runtime::template stationary_noise_resource<Resource>();
          if (!Spacetime::flat_surface() &&
              (!CUBIC || !resource.modulation->immutable_table)) {
            auto &state = owned->template get<Resource::KEY>();
            resource.phase_noise_current = state.phase_noise.prepare(
                *resource.modulation, frame.projection_conjugate);
            resource.phase_noise_previous = resource.phase_noise_current;
          }
        }
      }
    });
  }

private:
  ComposedDetail::ResourceStorage<ComposedDetail::ResourceRuntimeClock,
                                  typename Params::ResourceTypes>
      clocks; ///< Member clocks, excluding arena-owned burst schedulers.
  const Params *params;     ///< Live parameters.
  Storage *owned = nullptr; ///< Arena-owned per-resource state.
};

} // namespace Pullback
