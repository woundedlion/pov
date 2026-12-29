/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/platform/platform.h"

#include <array>
#include <limits>

#include "core/memory.h"
#include "core/math/geometry.h"
#include "core/math/3dmath.h"
#include "core/color/color.h"

/**
 * @file shading.h
 * @brief Fragment registers, mesh palette shading, edge distance and lighting helpers.
 */

/**
 * @brief Represents a "Fragment" or a potential pixel/vertex with associated
 * data registers.
 * @details A rasterizer refreshes only the fields its own documentation names;
 * age is an in/out register carried forward unless refreshed. Other
 * unrefreshed input registers hold their struct defaults when the rasterizer
 * builds a fresh Fragment, or are NaN in debug builds and stale in release
 * when it reuses one.
 * A boundary-aware Scan draw runs the base material on its ordinary registers
 * first. Its edge shader retains the base material's v0 and reads signed
 * contour distance in logical pixels from v1 (negative inside), tap coverage
 * from v2, and signed outward alignment from v3.
 * Material alpha and age flow through.
 * A shader must write color unconditionally and may read only registers
 * refreshed by its rasterizer or written by the shader itself, plus age.
 */
struct Fragment {
  math::Vector pos;  /**< Position (typically a unit vector on the sphere). */
  float v0 = 0.0f;   /**< Register 0 (usually normalized progress t) */
  float v1 = 0.0f;   /**< Register 1 (usually arc length/distance) */
  float v2 = 0.0f;   /**< Register 2 (stroke coverage or index/id) */
  float v3 = 0.0f;   /**< Register 3 (auxiliary) */
  float size = 1.0f; /**< Size metric (e.g. radius/apothem) for normalization */
  float age = 0.0f;  /**< Age of the operation/trail */
  Color4 color = Color4(0, 0, 0, 0); /**< Output Color (RGBA) */

#ifndef NDEBUG
  /** @brief Poisons input registers before a partial rasterizer refresh. */
  void poison_inputs() {
    const float invalid = std::numeric_limits<float>::quiet_NaN();
    pos = math::Vector(invalid, invalid, invalid);
    v0 = v1 = v2 = v3 = size = invalid;
  }
#endif

  /**
   * @brief Linear interpolation of the shading registers only.
   * @param a Start fragment.
   * @param b End fragment.
   * @param t Interpolation factor (0.0 to 1.0).
   * @return A fragment with v0-v3, age and size interpolated; pos and color keep
   * their struct defaults.
   */
  static Fragment lerp_registers(const Fragment &a, const Fragment &b,
                                 float t) {
    Fragment f;
    f.v0 = a.v0 + (b.v0 - a.v0) * t;
    f.v1 = a.v1 + (b.v1 - a.v1) * t;
    f.v2 = a.v2 + (b.v2 - a.v2) * t;
    f.v3 = a.v3 + (b.v3 - a.v3) * t;
    f.age = a.age + (b.age - a.age) * t;
    f.size = a.size + (b.size - a.size) * t;
    return f;
  }

  /**
   * @brief Linear interpolation between two fragments.
   * @param a Start fragment.
   * @param b End fragment.
   * @param t Interpolation factor (0.0 to 1.0).
   * @return The interpolated fragment; pos, v0-v3, age, size, and color are all
   * interpolated.
   */
  static Fragment lerp(const Fragment &a, const Fragment &b, float t) {
    Fragment f = lerp_registers(a, b, t);
    f.pos = a.pos + (b.pos - a.pos) * t;
    f.color = a.color.lerp(b.color, t);
    return f;
  }
};

/**
 * @brief Mutable view of a fragment's shading registers, without its position.
 * @details For passes that run after projection, where a written position
 * would plot at the stale screen coordinate.
 */
struct FragmentRegisters {
  float &v0;     /**< Register 0. */
  float &v1;     /**< Register 1. */
  float &v2;     /**< Register 2. */
  float &v3;     /**< Register 3. */
  float &size;   /**< Size metric. */
  float &age;    /**< Age of the operation/trail. */
  Color4 &color; /**< Output Color (RGBA). */

  /**
   * @brief Binds the view to one fragment's registers.
   * @param f Fragment whose registers the view exposes.
   */
  FragmentRegisters(Fragment &f)
      : v0(f.v0), v1(f.v1), v2(f.v2), v3(f.v3), size(f.size), age(f.age),
        color(f.color) {}
};

/**
 * @brief Normalized inward depth from the nearest face edge for a rasterized
 * fragment, in face-relative units.
 * @param f Rasterized fragment; v1 holds the signed edge distance (negative
 * inside the face) and size holds the face's reference size.
 * @return `-v1 / size` (inward depth in face-relative units), or 0 for
 * degenerate (near-zero-size) faces.
 */
inline float fragment_edge_dist(const Fragment &f) {
  return (f.size > math::TOLERANCE) ? (-f.v1 / f.size) : 0.0f;
}

/**
 * @brief The mesh face index carried by a rasterized fragment.
 * @param f Mesh-rasterized fragment; v2 holds the face index.
 * @return The face index.
 */
inline int mesh_face_index(const Fragment &f) { return static_cast<int>(f.v2); }

/**
 * @brief Resolves a fragment's palette slot from its face's topology class.
 * @tparam NumPalettes Palette count; the class index wraps modulo this.
 * @param f Rasterized fragment; v2 carries the integer face index.
 * @param topology Topology-class indices covering every rasterized face.
 * @param num_faces Length of `topology`; the face index must be in range.
 * @return The palette slot in [0, NumPalettes).
 */
template <size_t NumPalettes>
inline int mesh_topology_slot(const Fragment &f, const uint16_t *topology,
                              [[maybe_unused]] int num_faces) {
  int face_idx = mesh_face_index(f);
  HS_AUDIT_CHECK(face_idx >= 0 && face_idx < num_faces,
                 "mesh topology face index out of range");
  int topo_idx = topology[face_idx];
  return math::wrap(topo_idx, static_cast<int>(NumPalettes));
}

/**
 * @brief Face-topology fragment shading over a palette bank.
 * @tparam PaletteBank Indexable bank of palettes exposing `bank[i].get(t)`.
 * @tparam NumPalettes Palette count (deduced from `palette_idx`).
 * @param f Rasterized fragment; v2 carries the integer face index.
 * @param topology Topology-class indices covering every rasterized face.
 * @param num_faces Length of `topology`; the face index must be in range.
 * @param palette_bank Bank of per-class palettes.
 * @param palette_idx Maps a topology class to a palette slot in the bank.
 * @param gain Multiplier on the edge-distance gradient before clamping to [0,1].
 * @param opacity Output alpha.
 * @return The face's palette color shaded by edge distance, at `opacity`.
 * @details The class index wraps modulo NumPalettes.
 */
template <typename PaletteBank, size_t NumPalettes>
inline Color4
shade_mesh_topology(const Fragment &f, const uint16_t *topology, int num_faces,
                    PaletteBank &palette_bank,
                    const std::array<int, NumPalettes> &palette_idx, float gain,
                    float opacity) {
  float t = hs::clamp(fragment_edge_dist(f) * gain, 0.0f, 1.0f);
  int slot = mesh_topology_slot<NumPalettes>(f, topology, num_faces);
  Color4 c = palette_bank[palette_idx[slot]].get(t);
  c.alpha = opacity;
  return c;
}

/**
 * @brief Face-hoisted segue shade: the caller resolves the fragment's palette
 * once per face and passes it directly, so the per-fragment path skips the
 * topology-slot lookup and palette-bank indirection.
 * @tparam Palette Baked palette type exposing `Color4 get(float) const`.
 * @tparam SegueT Segue policy type exposing fill/grade/opacity hooks.
 * @param f Rasterized fragment.
 * @param palette The face's already-resolved palette.
 * @param gain Multiplier on the edge-distance gradient before clamping to [0,1].
 * @param segue Policy whose fill/grade/opacity hooks shape the fragment.
 * @param phase Segue phase for this fragment (face-local for per-face segues).
 * @return The shaded color; fully transparent when the segue's fill culls it.
 */
template <typename Palette, typename SegueT>
inline Color4 shade_mesh_topology(const Fragment &f, const Palette &palette,
                                  float gain, const SegueT &segue,
                                  float phase) {
  float t = hs::clamp(fragment_edge_dist(f) * gain, 0.0f, 1.0f);
  float cover = segue.fill(t, phase);
  if (cover <= 0.0f)
    return Color4();
  Color4 c = segue.grade(palette.get(t), phase);
  c.alpha = cover * segue.opacity(phase);
  return c;
}

/**
 * @brief Face-hoisted palette shader for the mesh scan path.
 * @details The caller resolves the face's palette and gradient scale once per
 * face. Writes frag.color unconditionally.
 * set_palette() must run before the first fragment; operator() audits
 * it (HS_AUDIT_CHECK). A column-time scan runs the form taking a sweep fraction `u`, which
 * moves the face's alpha, palette crossfade and counterpart weight linearly
 * from their previous-endpoint values at `u = 0` to the current ones at
 * `u = 1`. Values never given a previous endpoint are held.
 */
struct FacePaletteShader {
  float scale = 1.0f; ///< Multiplier mapping edge depth `-v1` to palette t.

private:
  float alpha = 1.0f;

public:
  /**
   * @brief Sets the ramp scale to gain divided by face size, or zero for a degenerate face.
   * @param size Face inradius.
   * @param gain Ramp coordinate at one inradius of inward depth.
   */
  void set_face_size(float size, float gain = 1.0f) {
    scale = size > math::TOLERANCE ? gain / size : 0.0f;
  }

  /**
   * @brief Sets the face's palette; the only way to populate it.
   * @param value Baked palette, which must be non-null.
   * @details Clears any crossfade set_blend() gave the previous face.
   */
  void set_palette(const BakedPalette *value) {
    HS_CHECK(value != nullptr, "FacePaletteShader requires a palette");
    palette = value;
    blend_to = nullptr;
  }

  /**
   * @brief Whether either frame endpoint samples the counterpart palette.
   * @param weight Current weight of the face's own palette.
   * @param previous_weight Its weight at the previous endpoint.
   * @return True when either weight is below one.
   */
  static constexpr bool needs_counterpart(float weight, float previous_weight) {
    return weight < 1.0f || previous_weight < 1.0f;
  }

  /**
   * @brief Sets or clears the palette the face's ramp blends toward.
   * @param value Counterpart palette, sampled at the same edge depth; null
   * clears it.
   * @param weight Weight of the face's own palette in [0, 1]; 1 clears the
   * counterpart.
   */
  void set_counterpart(const BakedPalette *value, float weight) {
    set_counterpart(value, weight, weight);
  }

  /**
   * @brief Sets the counterpart blend at both frame endpoints.
   * @param value Counterpart palette, sampled at the same edge depth; null
   * clears it.
   * @param weight Weight of the face's own palette at the current endpoint.
   * @param previous_weight That weight at the previous endpoint.
   * @details The counterpart is cleared when neither weight is below 1.
   */
  void set_counterpart(const BakedPalette *value, float weight,
                       float previous_weight) {
    const float current = hs::clamp(weight, 0.0f, 1.0f);
    counterpart = needs_counterpart(weight, previous_weight) ? value : nullptr;
    counterpart_weight = frac_to_q16(current);
    counterpart_current = current;
    counterpart_change = current - hs::clamp(previous_weight, 0.0f, 1.0f);
  }

  /** @brief Holds alpha constant across the frame.
   * @param value Alpha at both endpoints. */
  void set_alpha(float value) {
    alpha = value;
    alpha_change = 0.0f;
  }

  /**
   * @brief Sets the alpha at both frame endpoints.
   * @param current Alpha at the current endpoint.
   * @param previous Alpha at the previous endpoint.
   */
  void set_alpha(float current, float previous) {
    alpha = current;
    alpha_change = current - previous;
  }

  /**
   * @brief Shades the column-time form from a crossfade between two palettes.
   * @param from Palette at weight 0.
   * @param to Palette at weight 1.
   * @param weight Crossfade weight at the current endpoint, in [0, 1].
   * @param previous_weight Crossfade weight at the previous endpoint.
   * @details set_palette() supplies the plain form's palette, normally the
   * crossfade pre-blended at @p weight; it must run first.
   */
  void set_blend(const BakedPalette *from, const BakedPalette *to, float weight,
                 float previous_weight) {
    HS_CHECK(from != nullptr && to != nullptr,
             "FacePaletteShader crossfade requires both palettes");
    blend_from = from;
    blend_to = to;
    blend_current = weight;
    blend_change = weight - previous_weight;
  }

  /**
   * @brief Shades one fragment from its inward edge depth.
   * @param frag Fragment whose `v1` is read and whose colour is written.
   */
  void operator()(const math::Vector &, Fragment &frag) const {
    HS_AUDIT_CHECK(palette != nullptr);
    float t = hs::clamp(-frag.v1 * scale, 0.0f, 1.0f);
    Pixel c = palette->get_color_unit(t);
    if (counterpart != nullptr)
      c = counterpart->get_color_unit(t).lerp16(c, counterpart_weight);
    frag.color.color = c;
    frag.color.alpha = alpha;
  }

  /**
   * @brief Whether the column-time form changes across the frame.
   * @return True when the alpha, the counterpart weight or a crossfade set by
   *         set_blend() moves between the endpoints; otherwise every column
   *         shades as the plain form does.
   */
  bool moves() const {
    return alpha_change != 0.0f ||
           (counterpart != nullptr && counterpart_change != 0.0f) ||
           (blend_to != nullptr && blend_change != 0.0f);
  }

  /**
   * @brief Shades one fragment at a sweep fraction of the frame.
   * @param frag Fragment whose `v1` is read and whose colour is written.
   * @param u Sweep fraction of the shaded column, in [0, 1].
   */
  HS_HOT_INLINE void operator()(const math::Vector &, Fragment &frag,
                                float u) const {
    HS_AUDIT_CHECK(palette != nullptr);
    const float back = 1.0f - u;
    const float t = hs::clamp(-frag.v1 * scale, 0.0f, 1.0f);
    Pixel c = blend_to == nullptr
                  ? palette->get_color_unit(t)
                  : blend_from->get_color_unit(t).lerp16(
                        blend_to->get_color_unit(t),
                        frac_to_q16(blend_current - blend_change * back));
    if (counterpart != nullptr)
      c = counterpart->get_color_unit(t).lerp16(
          c, frac_to_q16(counterpart_current - counterpart_change * back));
    frag.color.color = c;
    frag.color.alpha = alpha - alpha_change * back;
  }

private:
  const BakedPalette *palette = nullptr;
  const BakedPalette *counterpart = nullptr;
  const BakedPalette *blend_from = nullptr;
  const BakedPalette *blend_to = nullptr;
  float blend_current = 0.0f;
  float blend_change = 0.0f;
  float counterpart_current = 1.0f;
  float counterpart_change = 0.0f;
  float alpha_change = 0.0f;
  uint16_t counterpart_weight = 0;
};

/** @brief Tangent tilt applied to the light before the half-vector sum. */
inline constexpr float BLINN_PHONG_TANGENT_TILT = 0.3f;
/** @brief Ambient floor of the metallic shade factor. */
inline constexpr float BLINN_PHONG_AMBIENT = 0.05f;
/** @brief Specular exponent of the metallic lobe. */
inline constexpr int BLINN_PHONG_SPECULAR_EXP = 32;

/**
 * @brief Unit half-vector for the metallic Blinn-Phong specular lobe, with the
 *        light tilted off-axis along the surface tangent.
 * @param view_dir Direction toward the viewer in world space (unit length).
 * @param tangent Surface tangent used to tilt the specular highlight off-axis.
 * @return The unit half-vector, or the un-normalized light + view_dir sum
 *         when that sum degenerates to near-zero length.
 * @details Headlight model: the light is the view direction tilted along the
 *          tangent. Depends on no per-pixel input.
 */
HS_O3_BEGIN
inline math::Vector blinn_phong_half(const math::Vector &view_dir,
                                     const math::Vector &tangent) {
  math::Vector light = view_dir + tangent * BLINN_PHONG_TANGENT_TILT;
  float ll = light.length();
  if (ll > math::TOLERANCE)
    light /= ll;
  math::Vector half = light + view_dir;
  float hl = half.length();
  if (hl > math::TOLERANCE)
    half /= hl;
  return half;
}

/**
 * @brief Metallic headlight shade factor: half-Lambert diffuse, tight
 *        specular, Fresnel rim.
 * @param normal_w Surface normal in world space (unit length).
 * @param view_dir Direction toward the viewer in world space (unit length);
 *        diffuse and Fresnel use this direction. Specular uses the tangent-
 *        tilted light encoded in half_w by blinn_phong_half().
 * @param half_w Unit half-vector from blinn_phong_half().
 * @param diffuse_w Weight of the half-Lambert diffuse term.
 * @param specular_w Weight of the specular term.
 * @param fresnel_w Weight of the Fresnel rim term.
 * @return Scalar shade factor (ambient base plus weighted diffuse/specular/
 *         Fresnel terms). The caller multiplies it by the surface color.
 */
inline float shade_blinn_phong(const math::Vector &normal_w,
                               const math::Vector &view_dir,
                               const math::Vector &half_w, float diffuse_w,
                               float specular_w, float fresnel_w) {
  float ndotv = math::dot(normal_w, view_dir);
  float half_lam = ndotv * 0.5f + 0.5f;
  float diffuse = half_lam * half_lam;

  float ndoth = fmaxf(0.0f, math::dot(normal_w, half_w));
  static_assert(BLINN_PHONG_SPECULAR_EXP == 32,
                "the squaring chain below spells exactly ^32");
  float spec = ndoth * ndoth;
  spec *= spec;
  spec *= spec;
  spec *= spec;
  spec *= spec;

  float fresnel = 1.0f - hs::clamp(ndotv, 0.0f, 1.0f);
  fresnel = fresnel * fresnel * fresnel;

  return BLINN_PHONG_AMBIENT + diffuse * diffuse_w + spec * specular_w +
         fresnel * fresnel_w;
}
HS_O3_END

/**
 * @brief Arena-backed fragment list with full shading registers.
 */
using Fragments = ArenaVector<Fragment>;
