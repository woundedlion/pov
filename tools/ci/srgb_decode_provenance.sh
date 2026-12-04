#!/usr/bin/env bash
# Regenerate the sRGB decode tables and diff them against the committed header.
#
# usage: srgb_decode_provenance.sh [cmake configure args...]
set -euo pipefail
# shellcheck source=tools/ci/common.sh
. "$(dirname "$0")/common.sh"

dir=${HS_SRGB_BUILD_DIR:-build/srgb-provenance}
cmake --preset tests -B "$dir" -DHS_INSTALL_GIT_HOOKS=OFF -DHS_REQUIRE_GENERATORS=ON "$@"
cmake --build "$dir" --target srgb_decode_gen
mkdir -p build/provenance
generated=$dir/srgb_decode_lut.generated.h
"$dir/tests/srgb_decode_gen" "$generated"
require_regenerated core/color/srgb_decode_lut.h "$generated" \
  scripts/generate_srgb_decode.cpp \
  "cmake --build \"$dir\" --target srgb_decode_gen && \"$dir/tests/srgb_decode_gen\""
