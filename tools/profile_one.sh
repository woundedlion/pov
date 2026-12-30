#!/bin/bash
# Capture one or more authored slots using the full shipping Phantasm image.
# Env knobs:
#   HS_PROFILE_TREE=<dir>   checkout to capture (default: this script's).
#   HS_PROFILE_OUT=<file>   capture log path (default: under build/prof/).
#   HS_PROFILE_LABEL=<tag>  suffix for the default log name.
# Set by qualify_phantasm.py and layout_pipeline.py to capture a cached image:
#   HS_PROFILE_PINNED_IMAGE, HS_PROFILE_PINNED_KEY, HS_PROFILE_PINNED_SOURCE,
#   HS_PROFILE_EXPECTED_HEX, HS_PROFILE_EXPECTED_ELF, HS_PROFILE_EXPECTED_MAP,
#   HS_PROFILE_VALIDATE_ONLY=1 (verify the pinned image, then exit).
set -euo pipefail
started=${EPOCHREALTIME:-}

usage() {
  echo "usage: $0 [--dry-run|--build-only] [--slots N] [--segment 0-3|--synchronized] [--screen-through N] Effect [timeout_seconds]" >&2
  exit 2
}

mode=capture
slots=1
segment=0
through=
while [[ ${1:-} == --* ]]; do
  case "$1" in
    --dry-run) mode=dry-run; shift ;;
    --build-only) mode=build-only; shift ;;
    --slots) [[ $# -ge 2 ]] || usage; slots=$2; shift 2 ;;
    --segment) [[ $# -ge 2 && -n $2 ]] || usage; segment=$2; shift 2 ;;
    --screen-through) [[ $# -ge 2 && -n $2 ]] || usage; through=$2; shift 2 ;;
    --synchronized) segment=; shift ;;
    *) usage ;;
  esac
done
[[ $# -ge 1 && $# -le 2 ]] || usage
effect=$1
timeout=${2:-3600}
[[ $effect =~ ^[A-Za-z][A-Za-z0-9]*$ ]] || usage
[[ $slots =~ ^[1-9][0-9]*$ && $timeout =~ ^[1-9][0-9]*$ ]] || usage
[[ -z $segment || $segment =~ ^[0-3]$ ]] || usage
if [[ -n $through ]]; then
  [[ $segment == 0 && $slots == 1 && $through =~ ^([2-9]|[1-9][0-9]+)$ ]] || usage
fi
if [[ ${HS_PROFILE_PC:-0} != 0 || ${HS_PROFILE_DEEP:-0} != 0 ]]; then
  echo 'Full-image capture uses shipping compile flags and runtime selection.' >&2
  exit 2
fi

TREE=${HS_PROFILE_TREE:-$(git -C "$(dirname "$0")" rev-parse --show-toplevel)}
cd "$TREE"
TREE=$(pwd -P)
source "$TREE/tools/device_lock.sh"
source "$TREE/tools/teensy_flash.sh"
source "$TREE/tools/fw_cache.sh"
if [[ -z ${HS_PROFILE_PINNED_IMAGE:-} ]]; then
  for override in $HS_FW_CACHE_VARS $HS_FW_CACHE_EXTERNAL_DIRS HS_HOT_LAYOUT_RECIPE; do
    if [[ -n ${!override:-} ]]; then
      echo "Unset $override to build the shipping Phantasm image." >&2
      exit 2
    fi
  done
fi
_hs_resolve_python
roster=$("$_HS_LOCK_PYTHON" tools/cpp_roster.py targets/Phantasm/phantasm_playlist.def)
index=$(awk -v effect="$effect" '$1 == effect { print NR - 1; found = 1 } END { if (!found) exit 1 }' <<< "$roster") || {
  echo "Effect is absent from the shipping Phantasm playlist: $effect" >&2
  exit 2
}
if [[ $mode == dry-run ]]; then
  printf 'image=phantasm effect=%s index=%s slots=%s segment=%s\n' "$effect" "$index" "$slots" "${segment:-synchronized}"
  if [[ -n $through ]]; then printf 'screen-through=%s\n' "$through"; fi
  exit 0
fi

pending_image=
cleanup() {
  hs_device_release
  hs_fw_stage_cleanup
  hs_tree_release
  if [[ -n $pending_image ]]; then rm -rf -- "$pending_image"; fi
}
hs_exit_traps cleanup
source_dirty=0
if [[ -n ${HS_PROFILE_PINNED_IMAGE:-} ]]; then
  # Paired sweeps stage independently from a verified cache without writing build outputs.
  hs_fw_stage_image "$HS_PROFILE_PINNED_IMAGE" phantasm "${HS_PROFILE_PINNED_KEY:?}"
  source_sha=$(git rev-parse HEAD)
  [[ $source_sha == "${HS_PROFILE_PINNED_SOURCE:?}" ]] || {
    echo "Pinned source changed before the sweep." >&2
    exit 2
  }
  for ext in hex elf map; do
    expected="HS_PROFILE_EXPECTED_${ext^^}"
    actual=$(sha256sum "$HS_FW_IMAGE/firmware.$ext" | cut -d ' ' -f1)
    [[ $actual == "${!expected:?}" ]] || {
      echo "Pinned $ext changed before the sweep." >&2
      exit 2
    }
  done
  if [[ ${HS_PROFILE_VALIDATE_ONLY:-0} == 1 ]]; then
    echo "Validated $HS_TEENSY_PORT index=$index slots=$slots sha256=$HS_PROFILE_EXPECTED_HEX"
    exit 0
  fi
else
  if [[ ${HS_PROFILE_VALIDATE_ONLY:-0} == 1 ]]; then
    echo 'HS_PROFILE_VALIDATE_ONLY requires HS_PROFILE_PINNED_IMAGE.' >&2
    exit 2
  fi
  acquire_tree_lock "$((timeout + 900))"
  source_sha=$(git rev-parse HEAD)
  source_status=$(git status --porcelain --untracked-files=normal)
  if [[ -n $source_status ]]; then source_dirty=1; fi
  hs_fw_cache_build phantasm
  built_sha=$(git rev-parse HEAD)
  if [[ $built_sha != "$source_sha" ]]; then source_dirty=1; fi
  if [[ -n $HS_FW_ENTRY ]]; then
    hs_fw_stage_image "$HS_FW_ENTRY" phantasm "$HS_FW_KEY"
    hs_tree_release
  else
    # An image the cache did not store may span a checkout change.
    built_status=$(git status --porcelain --untracked-files=normal)
    if [[ -n $built_status ]]; then source_dirty=1; fi
  fi
fi
suffix=full
if [[ $slots != 1 ]]; then suffix=full_${slots}slots; fi
if [[ -n $through ]]; then suffix=screen_$through; fi
if [[ -z $segment ]]; then
  suffix+=_sync
elif [[ $segment != 0 ]]; then
  suffix+=_seg$segment
fi
out=${HS_PROFILE_OUT:-build/prof/${effect,,}${HS_PROFILE_LABEL:+_$HS_PROFILE_LABEL}_$suffix.log}
artifact=${out%.log}_image
if [[ $mode == build-only ]]; then artifact=${out%.log}_build_image; fi
mkdir -p "$(dirname "$artifact")"
pending_image=$(mktemp -d "$artifact.new.XXXXXXXX")
for file in firmware.elf firmware.hex firmware.map; do
  cp "$HS_FW_IMAGE/$file" "$pending_image/$file"
done
image_hash=$(sha256sum "$pending_image/firmware.hex" | cut -d ' ' -f1)
echo "Phantasm firmware $image_hash from $source_sha"
publish_image() {
  mkdir -p "$artifact"
  mv -- "$pending_image"/firmware.{elf,hex,map} "$artifact/"
}
if [[ $mode == build-only ]]; then
  publish_image
  printf 'Archived firmware in %s\n' "$artifact"
  exit 0
fi

args=(--profile-start "$index" --profile-slots "$slots")
if [[ -n $segment ]]; then
  args+=(--profile-segment "$segment")
fi
if [[ -n $through ]]; then
  args+=(--screen-through "$through")
fi
hs_device_acquire "$effect" phantasm "$((timeout + 900))"
hs_teensy_flash "$HS_FW_IMAGE"
hs_tree_release
"$_HS_LOCK_PYTHON" tools/profile_capture.py --port "$HS_TEENSY_PORT" --seconds "$timeout" --out "$out" "${args[@]}"
{
  printf 'profile provenance: source_sha=%s\n' "$source_sha"
  if [[ $source_dirty == 1 ]]; then printf 'profile provenance: source_dirty=1\n'; fi
  printf 'profile provenance: phantasm_hex_sha256=%s\n' "$image_hash"
  printf 'profile provenance: artifact_phantasm_elf=%s\n' "$(hs_native_path "$artifact/firmware.elf")"
  printf 'profile provenance: port=%s\n' "$HS_TEENSY_PORT"
} >> "$out"
publish_image
if [[ -n $started ]]; then
  finished=$EPOCHREALTIME
  printf 'profile_one: elapsed_us=%s\n' "$((${finished/[.,]/} - ${started/[.,]/}))"
fi
