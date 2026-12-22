#!/usr/bin/env bash
# Cold warning capture for all environments, Profile variants and the render
# hash probe.
#
# A cached translation unit emits no warnings, so the object cache and
# .pio/build are wiped first; budget tens of minutes.
#
# usage: teensy_cold_build.sh [log]
set -euo pipefail

if [ "$#" -gt 1 ]; then
  echo "usage: $0 [log]" >&2
  exit 2
fi
log=${1:-teensy_build.log}
case "$log" in
  /*|[A-Za-z]:[\\/]*) ;;
  *) log="$PWD/$log" ;;
esac
# shellcheck source-path=SCRIPTDIR source=device_lock.sh
. "$(dirname "$0")/device_lock.sh"
TREE=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
cd "$TREE"
# shellcheck source=tools/profile_variants.sh
. tools/profile_variants.sh
hs_exit_traps
acquire_tree_lock || exit "$?"

export LC_ALL=C
rm -rf .pio/build_cache .pio/build
pio run -v 2>&1 | tee "$log"
PLATFORMIO_BUILD_FLAGS='-D HS_PROFILE_TARGET=MindSplatter -D HS_PROFILE_PC' \
  pio run -v -e profile 2>&1 | tee -a "$log"
for flags in "${HS_PROFILE_VARIANT_FLAGS[@]}"; do
  PLATFORMIO_BUILD_FLAGS="$flags" pio run -v -e profile 2>&1 | tee -a "$log"
done
PLATFORMIO_BUILD_FLAGS='-D HS_RENDER_HASH_PROBE' \
  pio run -v -e phantasm_rev12 2>&1 | tee -a "$log"
