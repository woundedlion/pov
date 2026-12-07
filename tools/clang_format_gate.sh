#!/usr/bin/env bash
# clang-format --dry-run --Werror over the whole tracked first-party C++ set.
#
# tools/build_pins.py --check pins the pathspec and exclusion regex to the
# extension set and exclusion regex tools/commit_checks.sh uses.
# xargs on an empty list exits 0, so the
# selection is asserted non-empty.
#
# usage: clang_format_gate.sh
set -eu

if [ "$#" -ne 0 ]; then
  echo "usage: $0" >&2
  exit 2
fi

cd "$(git rev-parse --show-toplevel)"

HS_CLANG_FORMAT_MAJOR=22
CF="${CLANG_FORMAT:-clang-format}"
major="$("$CF" --version | sed -n 's/.*version \([0-9][0-9]*\).*/\1/p')"
if [ "$major" != "$HS_CLANG_FORMAT_MAJOR" ]; then
  echo "clang-format $HS_CLANG_FORMAT_MAJOR is required; found ${major:-unknown}" >&2
  exit 1
fi

tmp=$(mktemp)
trap 'rm -f -- "$tmp"' EXIT

git ls-files -z -- '*.h' '*.hpp' '*.cpp' '*.cc' '*.inl' '*.ino' | grep -zvE '(^|/)core/vendor/FastNoiseLite\.h$|(^|/)core/color/color_luts\.h$|(^|/)core/color/gamut_lut\.h$|(^|/)core/color/srgb_decode_lut\.h$|(^|/)core/math/dodecahedral_group_tables\.h$|(^|/)effects/generated/|(^|/)core/mesh/relax_bakes_generated\.h$|(^|/)core/spatial/reaction_graph\.cpp$' > "$tmp" || true

if [ ! -s "$tmp" ]; then
  echo "no files selected -- the pathspec or exclusion regex is broken"
  exit 1
fi

xargs -0 "$CF" --dry-run --Werror --style=file < "$tmp"
