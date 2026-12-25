#!/usr/bin/env bash
# Build the release, debug and strict-FP WASM configurations and gate their
# first-party warnings, smoke-test the release and debug modules, audit pullback
# captures from the release and strict-FP builds, and exercise the daydream
# install and provenance path. Needs an activated emsdk.
#
# usage: wasm.sh <daydream-install-dir> [all|release|debug|strict-fp]
set -euo pipefail
# shellcheck source=tools/ci/common.sh
. "$(dirname "$0")/common.sh"

dd="${1:?usage: wasm.sh <daydream-install-dir> [all|release|debug|strict-fp]}"
flavor="${2:-all}"
case "$flavor" in
  all|release|debug|strict-fp) ;;
  *) echo "Unknown WASM flavor: $flavor" >&2; exit 2 ;;
esac
scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT

# DAYDREAM_DIR must exist at configure time and contain the install marker.
mkdir -p "$dd/src/app" "$dd/docs/screenshots" "$dd/generated/shader/patterns"
touch "$dd/src/app/daydream.js" "$dd/docs/screenshots/stale.png" \
  "$dd/docs/screenshots/unrelated.txt" "$dd/generated/shader/patterns/stale.shader.json"
mkdir -p build

build_wasm() {
  local preset="$1"
  shift
  cmake --preset "$preset" -DDAYDREAM_DIR="$dd" "$@"
  cmake --build --preset "$preset" --clean-first 2>&1 | tee "build/$preset-build.log"
}

audit_pullback() {
  local preset="$1" resolution
  cmake --build --preset "$preset" --target pullback_capture_wasm 2>&1 \
    | tee -a "build/$preset-build.log"
  python tools/pullback_capture.py --manifest-dir tests/data/pullback \
    --operations-output "$scratch/ops.bin"
  for resolution in 96x20 288x144; do
    node "build/$preset/pullback_capture_wasm.cjs" --resolution "$resolution" \
      --operations "$scratch/ops.bin" "$scratch/$preset-$resolution.bin"
  done
  python tools/pullback_capture.py --manifest-dir tests/data/pullback \
    --configuration "$preset" --backend-audit "$scratch"/"$preset"-*.bin
}

# Reject first-party warnings in all three configurations; sysroot warnings are excluded.
check_warnings() {
  local log="build/$1-build.log"
  if [ ! -f "$log" ]; then
    echo "::error::$log missing — the warning capture broke, so the gate proves nothing"
    exit 1
  fi
  if grep -nE '(^|[[:space:]/\\])(core|effects|workbench|hardware|targets|tools|tests)[/\\][^:[:space:]]+:[0-9]+:([0-9]+:)?[[:space:]]*warning:' "$log"; then
    echo "::error::first-party warning(s) in the WASM build — fix them (this target has no baseline)"
    exit 1
  fi
  if grep -nE '(^|[[:space:]])(<command line>(:[0-9]+){0,2}|em\+\+|emcc|wasm-ld|clang\+\+|clang)(\.exe)?:[[:space:]]*warning:' "$log"; then
    echo "::error::fileless toolchain warning(s) in the WASM build — fix them (this target has no baseline)"
    exit 1
  fi
  echo "No first-party or fileless toolchain warnings in the $1 build."
}

run_release() {
  build_wasm wasm-release
  node scripts/engine_payload_types.mjs build/wasm-release/holosphere_wasm.js
  node scripts/wasm_smoke.mjs build/wasm-release/holosphere_wasm.js
  audit_pullback wasm-release
  check_warnings wasm-release
}

run_debug() {
  build_wasm wasm-debug -DHS_WASM_DEV_BINDINGS=ON
  check_warnings wasm-debug
  node scripts/engine_payload_types.mjs build/wasm-debug/holosphere_wasm.js
  WASM_SMOKE_STACK_CEILING=6144 node scripts/wasm_smoke.mjs build/wasm-debug/holosphere_wasm.js
}

run_strict_fp() {
  build_wasm wasm-strict-fp
  audit_pullback wasm-strict-fp
  check_warnings wasm-strict-fp
}

case "$flavor" in
  all) run_release; run_debug; run_strict_fp ;;
  release) run_release ;;
  debug) run_debug; exit 0 ;;
  strict-fp) run_strict_fp; exit 0 ;;
esac

# Verify the installed provenance set and both directory installs.
cmake --build --preset wasm-release-install
while IFS= read -r f; do
  if [ ! -f "$dd/generated/$f" ]; then
    echo "::error::install did not produce $f — a consumer in the daydream checkout depends on it"
    exit 1
  fi
done < <(engine_bundle_files)
{
  engine_bundle_files
  if git -C "$dd" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    git -C "$dd" -c core.quotePath=false ls-files -- generated/ | sed 's|^generated/||'
  fi
} | LC_ALL=C sort -u > "$scratch/engine-expected.txt"
(
  cd "$dd/generated"
  find . -type f ! -path './shader/patterns/*' | sed 's|^./||'
) | LC_ALL=C sort > "$scratch/engine-installed.txt"
unbundled="$(LC_ALL=C comm -13 "$scratch/engine-expected.txt" "$scratch/engine-installed.txt")"
if [ -n "$unbundled" ]; then
  echo "::error::installed engine files missing from the deployment bundle list"
  printf '%s\n' "$unbundled"
  exit 1
fi
if [ ! -f "$dd/README.md" ]; then
  echo "::error::install did not produce README.md"
  exit 1
fi
if ! cmp -s README.md "$dd/README.md"; then
  echo "::error::installed README.md differs from the engine source"
  exit 1
fi
if [ -e "$dd/docs/screenshots/stale.png" ]; then
  echo "::error::install retained a stale mirrored screenshot"
  exit 1
fi
if [ ! -e "$dd/docs/screenshots/unrelated.txt" ]; then
  echo "::error::install removed unrelated screenshot-directory content"
  exit 1
fi
diff -u \
  <(cd docs/screenshots && find . -type f -name '*.png' | sort) \
  <(cd "$dd/docs/screenshots" && find . -type f -name '*.png' | sort)
# Exercise installed glue after file(CONFIGURE) rewriting.
node scripts/wasm_smoke.mjs "$dd/generated/holosphere_wasm.js"
if ! git rev-parse HEAD | diff - "$dd/generated/holosphere_wasm.sha"; then
  echo "::error::installed engine revision differs from the source checkout"
  cat "$dd/generated/holosphere_wasm.sha"
  exit 1
fi
( cd "$dd/generated" && sha256sum -c holosphere_wasm.wasm.sha256 )
for workspace in "$PWD" "$(pwd -W 2>/dev/null || true)"; do
  if [ -n "$workspace" ] && grep -aqF "$workspace" "$dd/generated/holosphere_wasm.wasm"; then
    echo "::error::release WASM embeds its checkout path and cannot be reproduced in another workspace"
    exit 1
  fi
done
# Compare the toolchain marker against the compiler that built the artifact.
recorded="$(awk '$1 == "emsdk" { print $2 }' "$dd/generated/holosphere_wasm.toolchain")"
emcc="$EMSDK/upstream/emscripten/emcc"
[ -e "$emcc" ] || emcc="$emcc.bat"
built_with="$("$emcc" -dumpversion | tr -d '\r')"
if [ "$recorded" != "$built_with" ]; then
  echo "::error::holosphere_wasm.toolchain records emsdk '$recorded', but this job built with $built_with"
  cat "$dd/generated/holosphere_wasm.toolchain"
  exit 1
fi
# The shipped configuration is wasm-release with developer bindings off.
field() { awk -v k="$1" '$1 == k { print $2 }' "$dd/generated/holosphere_wasm.toolchain"; }
if [ "$(field build_type)" != "Release" ] || [ "$(field dev_bindings)" != "OFF" ]; then
  echo "::error::holosphere_wasm.toolchain records build_type '$(field build_type)' / dev_bindings '$(field dev_bindings)'; the release install must record Release / OFF"
  cat "$dd/generated/holosphere_wasm.toolchain"
  exit 1
fi
echo "Provenance set produced, artifact hashes verified, toolchain recorded:"
cat "$dd/generated/holosphere_wasm.toolchain"

# The mirrored roster module matches its source; the mirrored shader documents have the source's file set.
cmp scripts/composed_effect_roster.mjs "$dd/generated/shader/composed_effect_roster.mjs"
( cd patterns && find_bundle_patterns . ! -name example.shader.json ) | sort > "$scratch/mirror-source.txt"
test ! -e "$dd/generated/shader/patterns/stale.shader.json"
( cd "$dd/generated/shader/patterns" && find_bundle_patterns . -maxdepth 1 ) | sort > "$scratch/mirror-installed.txt"
test -s "$scratch/mirror-source.txt"
test -s "$scratch/mirror-installed.txt"
diff -u "$scratch/mirror-source.txt" "$scratch/mirror-installed.txt"
