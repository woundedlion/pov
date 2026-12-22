#!/bin/bash
# Builds or reuses the environment's firmware under the checkout lock and
# flashes it to a claimed Teensy.
# usage: upload_one.sh <PlatformIO environment>
# HS_TEENSY_PORT, HS_DEVICE_WAIT, HS_UPLOAD_BACKEND, and HS_TYCMD apply.
set -euo pipefail
# shellcheck source-path=SCRIPTDIR source=device_lock.sh
. "$(dirname "$0")/device_lock.sh"
# shellcheck source-path=SCRIPTDIR source=teensy_flash.sh
. "$(dirname "$0")/teensy_flash.sh"
# shellcheck source-path=SCRIPTDIR source=fw_cache.sh
. "$(dirname "$0")/fw_cache.sh"
[ "$#" = 1 ] || { echo "usage: $0 <PlatformIO environment>" >&2; exit 2; }
ENV=$1
TREE=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
cd "$TREE"
cleanup() {
  hs_device_release
  hs_fw_stage_cleanup
  hs_tree_release
}
hs_exit_traps cleanup
acquire_tree_lock || exit "$?"
hs_fw_cache_build "$ENV"
if [ -n "$HS_FW_ENTRY" ]; then
  hs_fw_stage_image "$HS_FW_ENTRY" "$ENV" "$HS_FW_KEY"
  hs_tree_release
fi
hs_device_acquire upload "$ENV" 900 || exit "$?"
hs_teensy_flash "$HS_FW_IMAGE"
