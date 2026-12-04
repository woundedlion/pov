#!/usr/bin/env bash
# Stage the verified WASM install and its deployment integrity manifest.
set -euo pipefail
# shellcheck source=tools/ci/common.sh
. "$(dirname "$0")/common.sh"

dd="${1:?usage: package_engine.sh <daydream-install-dir> <bundle-dir>}"
bundle="${2:?usage: package_engine.sh <daydream-install-dir> <bundle-dir>}"
dd="$(cd -- "$dd" && pwd)"
mkdir -p -- "$bundle"
bundle="$(cd -- "$bundle" && pwd)"

while IFS= read -r f; do
  install -D -m 0644 "$dd/generated/$f" "$bundle/generated/$f"
done < <(engine_bundle_files)

mkdir -p "$bundle/generated/shader/patterns"
find_bundle_patterns "$dd/generated/shader/patterns" -maxdepth 1 |
  while IFS= read -r f; do
    cp -- "$f" "$bundle/generated/shader/patterns/"
  done

cp "$dd/README.md" "$bundle/"
mkdir -p "$bundle/docs/screenshots"
(
  cd "$dd/docs/screenshots" || exit
  find . -type f -name '*.png' -exec \
    cp --parents -t "$bundle/docs/screenshots" -- '{}' +
)
(
  cd "$bundle" || exit
  # shellcheck disable=SC2094
  find . -type f ! -name holosphere_engine.sha256 -print0 \
    | sort -z \
    | xargs -0 sha256sum > holosphere_engine.sha256
  sha256sum -c holosphere_engine.sha256
)
