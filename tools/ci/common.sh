# shellcheck shell=bash
# Values and helpers shared by the CI job scripts and the CI workflow; sourced,
# not run.

# CTest names of generated-table comparisons requiring pinned NumPy or clang-format.
export GENERATED_TESTS='^unit_(color_luts|gamut_lut|tangent_field_constants)$'

# Paths whose change runs the PCB suite.
export PCB_INPUTS='^(hardware/phantasm/|hardware/pov_segmented\.h$|tools/ci/kicad_config\.py$|tools/ci/common\.sh$|tools/run_python_tests\.py$|tools/git_files\.py$|\.github/workflows/ci\.yml$)'

last_green_push() {
  gh api "repos/$GITHUB_REPOSITORY/actions/workflows/ci.yml/runs?branch=master&event=push&status=success&per_page=1" \
    --jq '.workflow_runs[0].head_sha // empty'
}

engine_bundle_files() {
  printf '%s\n' \
    holosphere_wasm.js holosphere_wasm.wasm holosphere_wasm.sha \
    holosphere_wasm.wasm.sha256 holosphere_wasm.toolchain pov_segment_map.json \
    holosphere_wasm.d.ts holosphere_bindings.d.ts engine_types.d.ts \
    engine_contract.mjs segment_geometry.js segment_geometry.d.ts \
    shader/composed_effect_roster.mjs shader/shader_workbench.mjs \
    shader/sha256.mjs shader/engine_catalog.json
}

find_bundle_patterns() {
  find "$@" -type f \( -name '*.shader.json' -o -name catalog.json \)
}

# Top-level job keys in a GitHub Actions workflow.
ci_job_keys() {
  awk '
    /^[[:space:]]*#/ { next }
    /^jobs:[[:space:]]*(#.*)?$/ { injobs = 1; next }
    injobs && /^[^[:space:]]/ { injobs = 0 }
    injobs && /^  [^[:space:]]/ {
      if (!/^  ([A-Za-z0-9_-]+|"[A-Za-z0-9_-]+"|\047[A-Za-z0-9_-]+\047)[[:space:]]*:[[:space:]]*(#.*)?$/) {
        print "Unsupported workflow job entry: " $0 > "/dev/stderr"
        exit 1
      }
      sub(/^  ["\047]?/, ""); sub(/["\047]?[[:space:]]*:.*/, ""); print
    }
  ' "$1"
}

# Fail unless a regenerated file matches its committed copy in full.
# usage: require_regenerated <committed> <generated> <generator> <regenerate-command>
require_regenerated() {
  local committed=$1 generated=$2 generator=$3 regenerate=$4
  local name=${committed##*/}
  local report="build/provenance/${name%.*}.diff"
  mkdir -p "${report%/*}"
  if ! diff -u "$committed" "$generated" > "$report"; then
    head -40 "$report"
    echo "::error::$committed is out of sync with $generator"
    echo "Regenerate with: $regenerate"
    exit 1
  fi
  echo "Regenerated output matches $committed in full."
}
