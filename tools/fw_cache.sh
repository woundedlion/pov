#!/bin/bash
# Cache of built Teensy images keyed by the committed source tree, the
# PlatformIO environment, the build-flag variables and the installed PlatformIO
# toolchain. A checkout with uncommitted or untracked changes is never cached.
# Entries are shared by every worktree of the repository and hold
# firmware.elf/.hex/.map, build.log, envdump.txt (when captured) and meta.
#
# usage: fw_cache.sh build <env>...   reuse each image or `pio run -e <env>`
#                                     under the checkout lock and store it.
#                                     Reused images stay in the printed entry.
#                                     The build directory (`.pio/build`, or
#                                     `.pio/flags/<hash>` with flag variables
#                                     set) keeps its outputs.
#        fw_cache.sh key <env>        print the key; 3 = uncacheable checkout or inputs
#        fw_cache.sh get <env>        print the entry; 1 = miss, 3 = uncacheable
#        fw_cache.sh tree             print the clean checkout's tree hash
#        fw_cache.sh put <env> <tree> <build-log>
#                                     store <env> from a build of
#                                     clean tree <tree> that just finished
#        fw_cache.sh prune            keep the HS_FW_CACHE_KEEP newest entries
#
# Env knobs:
#   HS_FW_CACHE_DIR   cache root (default <git-common-dir>/fw-cache)
#   HS_FW_CACHE_KEEP  positive entry limit after a store (default 50)
#   HS_FW_CACHE=0     never reuse or store
#   HS_PIO_JOBS       `pio run -j` for builds
#   HS_FW_BUILD_DIRS_KEEP  flag-set build directories kept (default 8)

# Environment variables PlatformIO folds into a build.
HS_FW_CACHE_VARS="PLATFORMIO_BUILD_FLAGS PLATFORMIO_BUILD_UNFLAGS PLATFORMIO_BUILD_SRC_FLAGS PLATFORMIO_SRC_BUILD_FLAGS PLATFORMIO_BUILD_SRC_FILTER PLATFORMIO_SRC_FILTER PLATFORMIO_EXTRA_SCRIPTS"
# Directory overrides can include inputs outside the keyed checkout.
HS_FW_CACHE_EXTERNAL_DIRS="PLATFORMIO_LIB_EXTRA_DIRS PLATFORMIO_SRC_DIR PLATFORMIO_INCLUDE_DIR PLATFORMIO_LIB_DIR PLATFORMIO_BOARDS_DIR"
HS_FW_PIO_VERSION=""
HS_FW_KEY=""
HS_FW_MATERIAL=""
HS_FW_ENTRY=""
HS_FW_IMAGE=""
HS_FW_STAGE=""

hs_fw_cache_root() {
  if [ -n "${HS_FW_CACHE_DIR:-}" ]; then
    echo "$HS_FW_CACHE_DIR"
  else
    echo "$(git rev-parse --path-format=absolute --git-common-dir)/fw-cache"
  fi
}

# The checkout's tree hash; rc 3 when anything is uncommitted or untracked.
hs_fw_cache_tree() {
  local status
  status=$(git status --porcelain --untracked-files=normal) || return 2
  if [ -n "$status" ]; then
    echo "fw_cache: the checkout has uncommitted changes; image not cached" >&2
    return 3
  fi
  git rev-parse 'HEAD^{tree}'
}

_hs_fw_manifest_digests() {
  local label=$1 root=$2 manifest digest
  shift 2
  for manifest in "$@"; do
    [ -f "$manifest" ] || continue
    digest=$(sha256sum < "$manifest" | cut -c1-64)
    printf '%s/%s %s\n' "$label" "${manifest#"$root"/}" "$digest"
  done
}

hs_fw_cache_toolchain() {
  local core=${PLATFORMIO_CORE_DIR:-$HOME/.platformio}
  local platforms=${PLATFORMIO_PLATFORMS_DIR:-$core/platforms}
  local packages=${PLATFORMIO_PACKAGES_DIR:-$core/packages}
  printf '%s\n' "$HS_FW_PIO_VERSION"
  _hs_fw_manifest_digests platforms "$platforms" "$platforms"/teensy*/platform.json
  _hs_fw_manifest_digests packages "$packages" "$packages"/*teensy*/package.json
}

# Collapse argument separators while keeping quoted and escaped bytes.
_hs_fw_normalize_flags() {
  local value=$1 char quote='' spacer='' normalized='' escaped=0 i
  for ((i = 0; i < ${#value}; ++i)); do
    char=${value:i:1}
    if [ "$escaped" = 1 ]; then
      escaped=0
    elif [ "$char" = "\\" ] && [ "$quote" != "'" ]; then
      escaped=1
    elif [ -n "$quote" ]; then
      if [ "$char" = "$quote" ]; then quote=''; fi
    elif [ "$char" = '"' ] || [ "$char" = "'" ]; then
      quote=$char
    elif [[ "$char" == [[:space:]] ]]; then
      if [ -n "$normalized" ]; then spacer=' '; fi
      continue
    fi
    normalized+="$spacer$char"
    spacer=''
  done
  if [ -n "$normalized" ]; then printf '%q' "$normalized"; fi
}

hs_fw_cache_flags() {
  local var value
  for var in $HS_FW_CACHE_VARS; do
    value=${!var:-}
    printf '%s=' "$var"
    if [ -n "$value" ]; then
      case "$var" in
        PLATFORMIO_BUILD_SRC_FILTER|PLATFORMIO_SRC_FILTER|PLATFORMIO_EXTRA_SCRIPTS)
          printf '%q' "$value" ;;
        *)
          case "$value" in
            *$'\n'*|*,*|*\;*|*\!*) printf '%q' "$value" ;;
            *) _hs_fw_normalize_flags "$value" ;;
          esac ;;
      esac
    fi
    printf '\n'
  done
}

# Sets HS_FW_KEY and HS_FW_MATERIAL for <env> under the current environment.
hs_fw_cache_key() {
  local env=$1 tree toolchain var
  HS_FW_KEY=""
  HS_FW_MATERIAL=""
  for var in $HS_FW_CACHE_EXTERNAL_DIRS HS_HOT_LAYOUT_RECIPE; do
    if [ -n "${!var:-}" ]; then
      echo "fw_cache: $var overrides build inputs; image not cached" >&2
      return 3
    fi
  done
  tree=$(hs_fw_cache_tree) || return
  if [ -z "$HS_FW_PIO_VERSION" ]; then
    HS_FW_PIO_VERSION=$(pio --version) ||
      { echo "fw_cache: cannot fingerprint the PlatformIO toolchain" >&2; return 2; }
  fi
  toolchain=$(hs_fw_cache_toolchain) || return 2
  HS_FW_MATERIAL=$(
    printf 'fw-cache 2\ntree %s\nenv %s\n' "$tree" "$env"
    hs_fw_cache_flags
    printf '%s\n' "$toolchain"
  )
  HS_FW_KEY=$(printf '%s\n' "$HS_FW_MATERIAL" | sha256sum | cut -c1-32)
}

# PlatformIO wipes an environment's build directory when its flags change, so
# each flag set builds under its own directory: .pio/build without flags,
# .pio/flags/<hash> otherwise. PLATFORMIO_BUILD_DIR overrides.
hs_fw_build_dir() {
  local flags
  if [ -n "${PLATFORMIO_BUILD_DIR:-}" ]; then
    echo "$PLATFORMIO_BUILD_DIR"
    return
  fi
  flags=$(hs_fw_cache_flags)
  if ! grep -q '=.' <<<"$flags"; then
    echo .pio/build
  else
    echo ".pio/flags/$(printf '%s\n' "$flags" | sha256sum | cut -c1-12)"
  fi
}

# hs_fw_pio <env> [pio run args...]: `pio run` in the flag set's build
# directory, with -j $HS_PIO_JOBS when set. Keeps the HS_FW_BUILD_DIRS_KEEP
# (default 8) most recently used flag-set directories.
hs_fw_pio() {
  local env=$1 dir keep stale
  shift
  dir=$(hs_fw_build_dir)
  case $dir in
    .pio/flags/*)
      keep=$(hs_fw_keep HS_FW_BUILD_DIRS_KEEP 8) || return 2
      mkdir -p "$dir" && touch "$dir"
      # shellcheck disable=SC2012
      ls -1t .pio/flags | tail -n +$((keep + 1)) |
        while IFS= read -r stale; do rm -rf ".pio/flags/$stale"; done
      ;;
  esac
  PLATFORMIO_BUILD_DIR=$dir pio run -e "$env" ${HS_PIO_JOBS:+-j "$HS_PIO_JOBS"} "$@"
}

hs_fw_needs_map() {
  case $1 in
    phantasm|profile|profile_o3) return 0 ;;
    *) return 1 ;;
  esac
}

# rc 0 when <entry> is an intact image stored under <key>.
hs_fw_cache_check_entry() {
  local entry=$1 key=$2 env=$3 recorded actual ext
  [ -f "$entry/meta" ] && [ -f "$entry/build.log" ] || return 1
  [ "$(sed -n 's/^key //p' "$entry/meta")" = "$key" ] || return 1
  for ext in elf hex map; do
    if [ "$ext" = map ] && ! hs_fw_needs_map "$env"; then
      continue
    fi
    [ -f "$entry/firmware.$ext" ] || return 1
    recorded=$(sed -n "s/^${ext}_sha256 //p" "$entry/meta")
    actual=$(sha256sum "$entry/firmware.$ext" 2>/dev/null | cut -d' ' -f1) || return 1
    [ -n "$recorded" ] && [ "$recorded" = "$actual" ] || return 1
  done
}

hs_fw_stage_image() {
  local src=$1 env=$2 key=$3 dest
  if [ -z "$HS_FW_STAGE" ]; then
    mkdir -p .pio || return 1
    HS_FW_STAGE=$(mktemp -d .pio/hs-stage.XXXXXX) || return 1
  fi
  dest=$(mktemp -d "$HS_FW_STAGE/image.XXXXXX") || return 1
  cp "$src/meta" "$src/build.log" "$src/firmware.elf" "$src/firmware.hex" "$dest/" || return 1
  if hs_fw_needs_map "$env"; then
    cp "$src/firmware.map" "$dest/" || return 1
  fi
  if [ -f "$src/envdump.txt" ]; then
    cp "$src/envdump.txt" "$dest/" || return 1
  fi
  hs_fw_cache_check_entry "$dest" "$key" "$env" || {
    echo "fw_cache: $env image changed while staging" >&2
    return 1
  }
  HS_FW_IMAGE=$dest
}

hs_fw_stage_cleanup() {
  [ -z "$HS_FW_STAGE" ] || rm -rf -- "$HS_FW_STAGE"
}

# Sets HS_FW_KEY; on a hit sets HS_FW_ENTRY. rc 0 hit, 1 miss, 3 uncacheable,
# 2 error.
hs_fw_cache_lookup() {
  local env=$1 entry
  HS_FW_ENTRY=""
  hs_fw_cache_key "$env" || return
  [ "${HS_FW_CACHE:-1}" != 0 ] || return 1
  entry=$(hs_fw_cache_root)/$HS_FW_KEY
  if hs_fw_cache_check_entry "$entry" "$HS_FW_KEY" "$env"; then
    touch "$entry"
    HS_FW_ENTRY=$entry
    return 0
  fi
  return 1
}

hs_fw_cache_owned() {
  local dir=$1 key=${1##*/} first version
  [[ $key =~ ^[0-9a-f]{32}$ ]] && [ -d "$dir" ] && [ ! -L "$dir" ] &&
    [ -f "$dir/meta" ] && [ ! -L "$dir/meta" ] &&
    { IFS= read -r first && IFS= read -r version; } <"$dir/meta" &&
    [ "$first" = "key $key" ] && [[ $version =~ ^fw-cache\ [0-9]+$ ]]
}

# hs_fw_keep <variable> <default>: prints the retention count <variable> holds.
hs_fw_keep() {
  local keep=${!1-$2}
  keep=${keep#"${keep%%[!0]*}"}
  if ! [[ $keep =~ ^[1-9][0-9]{0,8}$ ]]; then
    echo "$1 must be a positive integer up to 999999999" >&2
    return 2
  fi
  printf '%s\n' "$keep"
}

hs_fw_cache_keep() {
  hs_fw_keep HS_FW_CACHE_KEEP 50 && return
  echo "HS_FW_CACHE=0 disables caching" >&2
  return 2
}

hs_fw_cache_prune() {
  local root keep stale row
  root=$(hs_fw_cache_root)
  keep=$(hs_fw_cache_keep) || return 2
  [ -d "$root" ] || return 0
  find "$root" -mindepth 1 -maxdepth 1 -type d -name '.hs-fw-store.??????' -mmin +1440 -print0 |
    while IFS= read -r -d '' stale; do
      if [ -f "$stale/.hs-fw-store" ] && [ ! -L "$stale/.hs-fw-store" ]; then
        rm -rf -- "$stale"
      fi
    done
  find "$root" -mindepth 1 -maxdepth 1 -type d -printf '%T@ %f\0' |
    while IFS= read -r -d '' row; do
      if hs_fw_cache_owned "$root/${row#* }"; then
        printf '%s\n' "$row"
      fi
    done | sort -rn | tail -n +$((keep + 1)) | while IFS= read -r row; do
      stale=$root/${row#* }
      if hs_fw_cache_owned "$stale"; then
        rm -rf -- "$stale"
      fi
    done
}

# hs_fw_cache_store <env> <image-dir> <build-log> [envdump]
# Stores the image of the key HS_FW_MATERIAL describes, provided the checkout
# still has that tree; sets HS_FW_ENTRY.
hs_fw_cache_store() {
  local env=$1 dir=$2 log=$3 envdump=${4:-} root tmp tree entry
  [ "${HS_FW_CACHE:-1}" != 0 ] || return 1
  hs_fw_cache_keep >/dev/null || return 2
  [ -n "$HS_FW_KEY" ] && [ "$(sed -n 's/^env //p' <<<"$HS_FW_MATERIAL")" = "$env" ] ||
    { echo "fw_cache: no key for $env" >&2; return 2; }
  tree=$(hs_fw_cache_tree) || return
  [ "$tree" = "$(sed -n 's/^tree //p' <<<"$HS_FW_MATERIAL")" ] ||
    { echo "fw_cache: the checkout changed during the $env build; not cached" >&2; return 1; }
  hs_fw_cache_key "$env" || return
  [ "$tree" = "$(sed -n 's/^tree //p' <<<"$HS_FW_MATERIAL")" ] ||
    { echo "fw_cache: the checkout changed during the $env build; not cached" >&2; return 1; }
  root=$(hs_fw_cache_root)
  mkdir -p "$root" || return 2
  tmp=$(mktemp -d "$root/.hs-fw-store.XXXXXX") || return 2
  if ! touch "$tmp/.hs-fw-store" ||
     ! cp "$dir/firmware.elf" "$dir/firmware.hex" "$tmp/" ||
     ! cp "$log" "$tmp/build.log" ||
     { { hs_fw_needs_map "$env" || [ -f "$dir/firmware.map" ]; } && ! cp "$dir/firmware.map" "$tmp/"; } ||
     { [ -n "$envdump" ] && ! cp "$envdump" "$tmp/envdump.txt"; }; then
    rm -rf "$tmp"
    return 2
  fi
  {
    printf 'key %s\n%s\n' "$HS_FW_KEY" "$HS_FW_MATERIAL"
    printf 'commit %s\n' "$(git rev-parse HEAD)"
    printf 'hex_sha256 %s\n' "$(sha256sum "$tmp/firmware.hex" | cut -d' ' -f1)"
    printf 'elf_sha256 %s\n' "$(sha256sum "$tmp/firmware.elf" | cut -d' ' -f1)"
    if [ -f "$tmp/firmware.map" ]; then
      printf 'map_sha256 %s\n' "$(sha256sum "$tmp/firmware.map" | cut -d' ' -f1)"
    fi
  } >"$tmp/meta"
  entry=$root/$HS_FW_KEY
  if ! hs_fw_cache_check_entry "$entry" "$HS_FW_KEY" "$env"; then
    rm -rf "$entry"
  fi
  if ! mv -T "$tmp" "$entry" 2>/dev/null; then
    rm -rf "$tmp"
    hs_fw_cache_check_entry "$entry" "$HS_FW_KEY" "$env" || return 2
  fi
  HS_FW_ENTRY=$entry
  hs_fw_cache_prune || echo "fw_cache: could not prune old entries" >&2
}

# Reuses or builds <env> and sets HS_FW_IMAGE to the directory to flash.
hs_fw_cache_build() {
  local env=$1 rc=0 log
  if hs_fw_cache_lookup "$env"; then
    HS_FW_IMAGE=$HS_FW_ENTRY
    tail -n 15 "$HS_FW_ENTRY/build.log"
    echo "fw_cache: $env reused $HS_FW_ENTRY"
    return 0
  else
    rc=$?
  fi
  [ "$rc" != 2 ] || return 2
  log=$(mktemp "${TMPDIR:-/tmp}/hs-fw-build.XXXXXX") || return 2
  if ! (set -o pipefail; hs_fw_pio "$env" 2>&1 | tee "$log"); then
    rm -f "$log"
    return 1
  fi
  HS_FW_IMAGE=$(hs_fw_build_dir)/$env
  if [ "$rc" = 1 ] && hs_fw_cache_store "$env" "$HS_FW_IMAGE" "$log"; then
    HS_FW_IMAGE=$HS_FW_ENTRY
    echo "fw_cache: $env stored $HS_FW_ENTRY"
  fi
  rm -f "$log"
}

if [ "${BASH_SOURCE[0]}" = "$0" ]; then
  set -uo pipefail
  usage() {
    echo "usage: $0 build <env>... | key <env> | get <env> | tree | put <env> <tree> <build-log> | prune" >&2
    exit 2
  }
  cd "$(git -C "$(dirname "$0")" rev-parse --show-toplevel)" || exit 2
  case "${1:-}" in
    build)
      shift
      [ "$#" -gt 0 ] || usage
      # shellcheck source-path=SCRIPTDIR source=device_lock.sh
      . "$PWD/tools/device_lock.sh"
      TREE=$PWD
      hs_exit_traps
      acquire_tree_lock || exit "$?"
      status=0
      for env in "$@"; do
        hs_fw_cache_build "$env" || status=1
      done
      exit "$status"
      ;;
    key)
      [ "$#" = 2 ] || usage
      hs_fw_cache_key "$2" || exit
      echo "$HS_FW_KEY"
      ;;
    get)
      [ "$#" = 2 ] || usage
      hs_fw_cache_lookup "$2" || exit
      echo "$HS_FW_ENTRY"
      ;;
    tree)
      [ "$#" = 1 ] || usage
      hs_fw_cache_tree
      ;;
    put)
      [ "$#" = 4 ] || usage
      hs_fw_cache_key "$2" || exit
      [ "$(sed -n 's/^tree //p' <<<"$HS_FW_MATERIAL")" = "$3" ] ||
        { echo "fw_cache: the checkout is no longer at tree $3; not cached" >&2; exit 1; }
      hs_fw_cache_store "$2" "$(hs_fw_build_dir)/$2" "$4" || exit
      echo "$HS_FW_ENTRY"
      ;;
    prune)
      [ "$#" = 1 ] || usage
      hs_fw_cache_prune
      ;;
    *) usage ;;
  esac
fi
