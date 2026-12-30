#!/usr/bin/env bash
# Run pre-push CI and optional local mirrors of GitHub jobs.
#
# usage: local_ci.sh                  default jobs for this clean checkout
#        local_ci.sh <job>...         the named jobs in this clean checkout
#        local_ci.sh --commit <sha>... [-- <job>...]
#                                     default or named jobs on each commit,
#                                     in the dedicated local-CI worktree
#        local_ci.sh --new-guards <tip> <remote-sha>
#                                     new guards in the pushed range need a
#                                     death case (pre-push)
#        local_ci.sh --list           the job table
#        local_ci.sh --plan           default jobs for the committed changes
#        local_ci.sh --check          verify the table names every ci.yml job
set -euo pipefail

# ci.yml job | the function that runs it here, or "skip: <reason>"
JOBS='
wasm-catalog|job_wasm_catalog
lint|job_lint
clang-format|job_clang_format
license-headers|job_license_headers
docs-markdown|job_docs_markdown
docs-images|job_docs_images
docs-coverage|job_docs_coverage
lut-provenance|job_lut_provenance
reaction-graph-provenance|job_reaction_graph_provenance
gamut-lut-provenance|job_gamut_lut_provenance
patterns-provenance|job_patterns_provenance
screenshot-gallery|job_screenshot_gallery
python-tests|job_python_tests
scripts-unit-tests|job_scripts_unit_tests
windows-tests|job_windows_tests
windows-smoke|job_windows_smoke
srgb-decode-provenance|job_srgb_decode_provenance
optimized-tests|job_optimized_tests
fastmath-smoke|job_fastmath_smoke
wasm|job_wasm
wasm-smoke|job_wasm_smoke
teensy-size|job_teensy_size
teensy-phantasm|job_teensy_phantasm
teensy-warnings|job_teensy_warnings
pcb-tests|job_pcb_tests
docs-doxygen|job_docs_doxygen
sanitizers|skip: ASan and UBSan runtimes are Linux-only here
test-header-contracts|skip: windows-tests builds this target; GitHub runs it as its own job
thread-sanitizer|skip: TSan runs on GitHub
code-coverage|skip: instrumented coverage runs on GitHub
physical-display|job_physical_display
tangent-field-provenance|job_tangent_field_provenance
render-hash-report|skip: run render_diff.sh --report <base> to compare the working tree with a base commit
'

# Table jobs with no ci.yml job.
LOCAL_ONLY=(windows-tests windows-smoke wasm-catalog wasm-smoke teensy-phantasm docs-coverage
  physical-display tangent-field-provenance)

# Full suites and checks requiring the GitHub toolchain.
MANUAL=(windows-tests optimized-tests fastmath-smoke wasm wasm-smoke teensy-size teensy-warnings docs-doxygen)

# Lanes that run beside the other jobs, each one's jobs in order; jobs that
# share a build tree share a lane.
LANES=('windows-smoke windows-tests srgb-decode-provenance physical-display' 'python-tests')

# Live processes, not cores or memory, exhaust the Windows desktop heap, after
# which new processes fail with 0xc0000142; the lanes cap their fan-out.
export CMAKE_BUILD_PARALLEL_LEVEL="${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
export HS_PYTHON_TEST_WORKERS="${HS_PYTHON_TEST_WORKERS:-4}"

# Paths whose change runs the local Python suites; ci.yml runs them always.
PYTHON_INPUTS='[.]py$|^tools/|^hardware/|^[.]githooks/|^[.]github/|^requirements/|^core/|^targets/|^effects/|^workbench/|^tests/|^docs/profiles/|^scripts/(check_profiles|shipping_profiles|effect_roster|exit)[.]mjs$|^ruff[.]toml$|^justfile$|^platformio[.]ini$|^CMakeLists[.]txt$|^README[.]md$|^CONTRIBUTING[.]md$|^LICENSE$|^[.]gitignore$|^cmake/|^Doxyfile$|^[.]clang-format$'

BUILD_INPUTS='^(CMakeLists[.]txt|CMakePresets[.]json)$|^cmake/'
ENGINE_INPUTS='^(core|effects|workbench)/|^targets/[^/]+[.]h$'
NATIVE_INPUTS="$BUILD_INPUTS|$ENGINE_INPUTS|"'^(hardware|tests)/|^targets/wasm/[^/]+[.]h$|^tools/(pc_sampler|profile_clock|profile_isr_window)[.]h$'
FIRMWARE_INPUTS="$ENGINE_INPUTS|"'^platformio[.]ini$|^cmake/engine_sources[.]ini$|^targets/Phantasm/phantasm_playlist[.]def$|^tools/(pio_ccache|hot_layout|cpp_roster|elf32|layout_audit|layout_cache|layout_records|stub_order)[.]py$|^hardware/.*[.](h|cpp)$|^targets/(Bench|Holosphere|Phantasm|Profile)/.*[.](h|cpp|ino)$|^tools/(teensy_.*|phantasm[.]ld|phantasm_layout[.]json)$'
PHYSICAL_DISPLAY_INPUTS="$BUILD_INPUTS|"'^(core|effects)/|^hardware/.*[.]h$|^targets/[^/]+[.]h$|^tests/(plot_scan/|scan/|sdf/|filter/|test_(plot_scan|scan|sdf|filter)[.]h$)|^tests/[^/]+_(util|oracle|fixture|harness|configs|access|reference)[.]h$|^tests/(CMakeLists[.]txt|[^/]+[.]cmake)$|^tools/ci/p1_plot_scan[.]sh$'

job_wasm_catalog() {
  export EMSDK="${EMSDK:-../emsdk}"
  cmake --preset wasm-release -DDAYDREAM_DIR="${DAYDREAM_DIR:-../daydream}"
  cmake --build --preset wasm-release --target engine_catalog_wasm
  node build/wasm-release/engine_catalog_wasm.cjs > "$scratch/engine_catalog.json"
  if ! cmp -s scripts/engine_catalog.json "$scratch/engine_catalog.json"; then
    echo "scripts/engine_catalog.json differs from the wasm32 operator catalog." >&2
    echo "Regenerate with cmake --build --preset wasm-release --target regenerate_engine_catalog" >&2
    return 1
  fi
  echo "The wasm32 operator catalog matches scripts/engine_catalog.json."
}
job_lint() { just lint; }
job_clang_format() { just clang-format; }
job_license_headers() { python tools/license_check.py; }

# CI checks the docs against daydream at the revision build_pins.py pins.
job_docs_markdown() {
  local daydream="${DAYDREAM_DIR:-../daydream}" target="$PWD/build/local-ci/daydream" pin
  pin="$(python tools/build_pins.py daydream)"
  prepare_owned_worktree "$daydream" "$target" "$pin" hs-local-ci-docs-owner local_ci
  bash tools/ci/docs_markdown.sh "$target"
}
job_docs_images() { python tools/docs_images.py; }
job_docs_coverage() { just docs-coverage; }
job_lut_provenance() { bash tools/ci/lut_provenance.sh; }
job_reaction_graph_provenance() { bash tools/ci/reaction_graph_provenance.sh; }
job_gamut_lut_provenance() {
  if [ "${HS_LOCAL_CI_DEFAULT:-0}" = 1 ] &&
    unchanged_since_origin '^(tools/gen_gamut_lut[.]py|tools/generated_check[.]py|core/color/gamut_lut[.]h|requirements/numpy[.]txt)$'; then
    echo "Gamut LUT generation inputs are unchanged. Checking the runtime mirrors."
    python - <<'PY'
from tools.gen_gamut_lut import check_angle_roundtrip, check_mirrors

angles_ok = check_angle_roundtrip()
mirrors_ok = check_mirrors("core/color/color_space.h", "core/math/fast_math.h")
raise SystemExit(not (angles_ok and mirrors_ok))
PY
  else
    python tools/gen_gamut_lut.py --check
  fi
}
job_patterns_provenance() { bash tools/ci/patterns_provenance.sh; }
job_screenshot_gallery() { bash tools/ci/screenshot_gallery.sh; }
skip_job() {
  echo "SKIP $1"
  exit 77
}
job_python_tests() {
  if [ "${HS_LOCAL_CI_DEFAULT:-0}" = 1 ] &&
    unchanged_since_origin "$PYTHON_INPUTS"; then
    skip_job "No Python suite inputs changed since origin/master."
  fi
  # The PCB suite runs as its own job.
  bash tools/ci/python_tests.sh --exclude hardware/phantasm/gen/tests
}
job_scripts_unit_tests() { bash tools/ci/scripts_tests.sh; }
job_windows_tests() { bash tools/ci/native_suite.sh; }
job_windows_smoke() {
  cmake --preset tests -DHS_INSTALL_GIT_HOOKS=OFF -DHS_REQUIRE_GENERATORS=ON
  cmake --build --preset tests --target test_engine
  HS_SMOKE_FRAMES=120 HS_SKIPS_ARE_ERRORS=1 HS_BUFFER_FREE_WATCHDOG_US=30000000 \
    build/tests/tests/test_engine plot_scan sdf pullback solids branch_growth
}
job_physical_display() { bash tools/ci/p1_plot_scan.sh; }
job_tangent_field_provenance() {
  if [ "${HS_LOCAL_CI_DEFAULT:-0}" = 1 ] &&
    unchanged_since_origin '^(tools/gen_tangent_field_constants[.]py|tools/generated_check[.]py|core/math/tangent_field_constants[.]h|requirements/numpy[.]txt)$'; then
    skip_job "Tangent-field constant inputs are unchanged since origin/master."
  fi
  python tools/gen_tangent_field_constants.py --check
}
job_srgb_decode_provenance() { bash tools/ci/srgb_decode_provenance.sh; }
# Hosts other than Linux omit the fastmath flavour.
job_optimized_tests() {
  local flavor
  for flavor in ieee ndebug-death; do
    HS_CI_BUILD_DIR="build/optimized-$flavor" bash tools/ci/optimized.sh "$flavor"
  done
  if [ "$(uname -s)" = Linux ]; then
    HS_CI_BUILD_DIR=build/optimized-fastmath bash tools/ci/optimized.sh fastmath \
      -DCMAKE_CXX_COMPILER=clang++-22
  fi
}
job_fastmath_smoke() {
  if [ "$(uname -s)" != Linux ]; then
    echo "fastmath-smoke requires Linux with Clang 22. Windows fast-math codegen differs." >&2
    return 1
  fi
  HS_CI_BUILD_DIR=build/optimized-fastmath-smoke bash tools/ci/optimized.sh fastmath-smoke \
    -DCMAKE_CXX_COMPILER=clang++-22
}
job_wasm_smoke() {
  local preset dev_bindings
  local -a smoke_env
  export EMSDK="${EMSDK:-../emsdk}"
  for preset in wasm-release wasm-debug; do
    smoke_env=(-u WASM_SMOKE_STACK_CEILING)
    dev_bindings=OFF
    if [ "$preset" = wasm-debug ]; then
      smoke_env=(WASM_SMOKE_STACK_CEILING=6144)
      dev_bindings=ON
    fi
    cmake --preset "$preset" -DDAYDREAM_DIR="${DAYDREAM_DIR:-../daydream}" \
      -DHS_WASM_DEV_BINDINGS="$dev_bindings"
    cmake --build --preset "$preset" --target holosphere_wasm
    env "${smoke_env[@]}" node scripts/wasm_smoke.mjs \
      "build/$preset/holosphere_wasm.js" --stack-only
    node scripts/engine_payload_types.mjs "build/$preset/holosphere_wasm.js"
  done
}
job_wasm() {
  # shellcheck disable=SC1091
  . "${EMSDK:-../emsdk}/emsdk_env.sh" >/dev/null
  rm -rf build/local-ci/daydream-install
  bash tools/ci/wasm.sh "$PWD/build/local-ci/daydream-install"
}
# The profiling variants compile here unless teensy-warnings' cold build runs.
job_teensy_size() {
  local args=()
  if [[ " ${HS_LOCAL_CI_JOBS:-} " != *" teensy-warnings "* ]]; then
    args=("$PWD/build/local-ci/pio")
  fi
  bash tools/device_lock.sh tree bash tools/ci/teensy_size.sh "${args[@]}"
}
job_teensy_warnings() { bash tools/ci/teensy_warnings.sh; }
job_teensy_phantasm() { bash tools/device_lock.sh tree python tools/teensy_size_table.py phantasm; }
job_pcb_tests() {
  # shellcheck source=tools/ci/common.sh
  . tools/ci/common.sh
  local suite=hardware/phantasm/gen/tests changes path name paths=() test_files=()
  if [ "${HS_LOCAL_CI_DEFAULT:-0}" = 1 ]; then
    paths=(':(exclude).github/workflows/ci.yml')
  fi
  if [ "${HS_LOCAL_CI_DEFAULT:-0}" = 1 ] &&
    unchanged_since_origin "$PCB_INPUTS" "${paths[@]}"; then
    skip_job "No PCB inputs changed since origin/master."
  fi
  if [ "${HS_LOCAL_CI_DEFAULT:-0}" = 1 ] &&
    unchanged_since_origin "$PCB_INPUTS" "${paths[@]}" ":(exclude)$suite"; then
    changes="$(changed_since_origin "$suite")" || return 1
    while IFS= read -r path; do
      name="${path#"$suite"/}"
      if [[ "$name" != test*.py || "$name" == */* || ! -f "$path" ]]; then
        test_files=()
        break
      fi
      test_files+=("$name")
    done <<<"$changes"
  fi
  export KICAD_CONFIG_HOME="$PWD/build/local-ci/kicad-config"
  python tools/ci/kicad_config.py "$KICAD_CONFIG_HOME"
  if [ "${#test_files[@]}" = 0 ]; then
    python tools/run_python_tests.py --suite "$suite"
  else
    for name in "${test_files[@]}"; do
      python tools/run_python_tests.py --suite "$suite" --only "$name"
    done
  fi
}
job_docs_doxygen() (
  local config_dir
  config_dir=$(mktemp -d)
  trap 'rm -rf -- "$config_dir"' EXIT
  cp Doxyfile "$config_dir/Doxyfile"
  bash tools/ci/apply_doxygen_theme.sh "$config_dir/Doxyfile"
  python tools/doc_coverage.py --linker-filter >> "$config_dir/Doxyfile"
  bash tools/ci/docs_doxygen.sh "$config_dir/Doxyfile"
)

changed_since_origin() {
  local base
  base="$(git merge-base HEAD origin/master 2>/dev/null)" || return 1
  git diff --name-only --no-renames "$base" HEAD -- "$@"
}

# A failed diff keeps the check enabled.
unchanged_since_origin() {
  local changed pattern=$1
  shift
  changed="$(changed_since_origin "$@")" || return 1
  ! grep -E -e "$pattern" -e '^"' <<<"$changed" >/dev/null
}

table() { printf '%s\n' "$JOBS" | sed '/^$/d'; }
runner_of() { table | awk -F'|' -v job="$1" '$1 == job { print $2 }'; }

default_jobs() {
  local job inputs
  while IFS= read -r job; do
    case "$job" in
      windows-smoke) inputs=$NATIVE_INPUTS ;;
      teensy-phantasm) inputs=$FIRMWARE_INPUTS ;;
      physical-display) inputs=$PHYSICAL_DISPLAY_INPUTS ;;
      *) inputs= ;;
    esac
    if [ -n "$inputs" ] && unchanged_since_origin "$inputs"; then
      echo "$job skipped: no matching inputs changed since origin/master." >&2
    else
      printf '%s\n' "$job"
    fi
  done < <(table | awk -F'|' '$2 !~ /^skip:/ { print $1 }' \
    | grep -vxF -f <(printf '%s\n' "${MANUAL[@]}"))
}

check_table() {
  local workflow="${HS_CI_WORKFLOW:-.github/workflows/ci.yml}" missing extra
  # shellcheck source=tools/ci/common.sh
  . tools/ci/common.sh
  ci_job_keys "$workflow" | sed '/^ci-green$/d' | sort > "$scratch/workflow-jobs"
  [ -s "$scratch/workflow-jobs" ] || { echo "local_ci: no jobs parsed from $workflow" >&2; return 1; }
  table | cut -d'|' -f1 | sort > "$scratch/table-jobs"
  missing="$(comm -23 "$scratch/workflow-jobs" "$scratch/table-jobs")"
  extra="$(comm -13 "$scratch/workflow-jobs" "$scratch/table-jobs" \
    | grep -vxF -f <(printf '%s\n' "${LOCAL_ONLY[@]}") || true)"
  [ -z "$missing" ] || echo "local_ci: ci.yml jobs with no local runner or skip reason: $missing" >&2
  [ -z "$extra" ] || echo "local_ci: table jobs absent from ci.yml: $extra" >&2
  [ -z "$missing$extra" ]
}

validate_jobs() {
  local job runner
  for job in "$@"; do
    runner="$(runner_of "$job")"
    case "$runner" in
      "") echo "local_ci: unknown job $job" >&2; return 2 ;;
      skip:*) echo "local_ci: $job: ${runner#skip: }" >&2; return 2 ;;
    esac
  done
}

cancel_groups() {
  local pid
  trap '' INT TERM
  for pid in "${pids[@]}"; do
    kill -TERM -- "-$pid" 2>/dev/null || true
  done
  wait "${pids[@]}" 2>/dev/null || true
  exit "$1"
}

# Register the process group before acting on an interrupt.
start_group() {
  local interrupted=0
  trap 'interrupted=130' INT
  trap 'interrupted=143' TERM
  set -m
  # A trapped TERM waits for the foreground command's cleanup.
  { trap 'exit 143' TERM; "$@"; } </dev/null &
  pids+=("$!")
  set +m
  trap 'cancel_groups 130' INT
  trap 'cancel_groups 143' TERM
  [ "$interrupted" = 0 ] || cancel_groups "$interrupted"
}

run_jobs() {
  local logs="build/local-ci/logs" job
  [ "$#" -gt 0 ] || { echo "local_ci: no jobs selected" >&2; return 2; }
  validate_jobs "$@"
  if [ -n "$(git status --porcelain)" ]; then
    echo "local_ci: the checkout has uncommitted changes; run it on a clean commit." >&2
    return 1
  fi
  check_table
  export HS_LOCAL_CI_JOBS="$*"
  mkdir -p "$logs"
  table | grep '|skip:' | sed 's/|skip: */ skipped: /' || true
  local lane laned=" " jobs pids=() pid rest=() status=0
  for job in wasm-catalog docs-coverage; do
    case " $* " in
      *" $job "*)
        run_lane "$logs" "$job" || return 1
        laned+="$job "
        ;;
    esac
  done
  case " $* " in
    *" pcb-tests "*)
      run_lane "$logs" pcb-tests || status=1
      laned+="pcb-tests "
      ;;
  esac
  for lane in "${LANES[@]}"; do
    jobs=()
    for job in $lane; do
      case " $* " in *" $job "*) jobs+=("$job"); laned+="$job " ;; esac
    done
    if [ "${#jobs[@]}" -gt 0 ]; then
      start_group run_lane "$logs" "${jobs[@]}"
    fi
  done
  for job in "$@"; do
    case "$laned" in *" $job "*) ;; *) rest+=("$job") ;; esac
  done
  if [ "${#rest[@]}" -gt 0 ]; then
    start_group run_lane "$logs" "${rest[@]}"
  fi
  for pid in "${pids[@]}"; do
    wait "$pid" || status=1
  done
  trap - INT TERM
  [ "$status" = 0 ] || return 1
  echo "local CI passed at $(git rev-parse --short HEAD)."
}

# Runs jobs in order, stopping at the first failure.
run_lane() {
  local logs=$1 job runner start reason
  shift
  for job in "$@"; do
    runner="$(runner_of "$job")"
    start=$SECONDS
    # A separate process keeps errexit live inside the job function.
    if bash "$self" --run-one "$runner" > "$logs/$job.log" 2>&1; then
      echo "PASS $job ($((SECONDS - start)) s)"
    elif [ "$?" = 77 ] && reason="$(tail -n 1 "$logs/$job.log")" && [[ "$reason" == "SKIP "* ]]; then
      echo "SKIP $job: ${reason#SKIP }"
    else
      echo "FAIL $job ($((SECONDS - start)) s); log: $PWD/$logs/$job.log"
      tail -n 60 "$logs/$job.log"
      return 1
    fi
  done
}

run_commit_jobs() {
  cd "$1"
  shift
  exec bash tools/local_ci.sh "$@"
}

# Prepares the dedicated worktree for each commit and runs the commit's own copy
# of this script there. Only full runs use the passed-commit record.
run_commits() {
  local common main dir lock passed sha entry npm_stamp lock_blob env_dir env_target
  local commits=() jobs=() pids=()
  while [ "$#" -gt 0 ] && [ "$1" != -- ]; do
    commits+=("$1")
    shift
  done
  if [ "$#" -gt 0 ]; then
    shift
    [ "$#" -gt 0 ] || { echo "local_ci: -- requires job names" >&2; return 2; }
    jobs=("$@")
  fi
  [ "${#commits[@]}" -gt 0 ] || { echo "local_ci: --commit requires commits" >&2; return 2; }
  validate_jobs "${jobs[@]}"
  common="$(git rev-parse --path-format=absolute --git-common-dir)"
  main="$(dirname "$common")"
  dir="${HS_LOCAL_CI_DIR:-$(dirname "$main")/temp/$(basename "$main")-local-ci}"
  lock="$common/hs-local-ci.lock"
  passed="$common/hs-local-ci-passed"
  local ready
  echo "local_ci: acquiring $lock. Waiting for any active local CI run to finish." >&2
  coproc CI_GUARD { exec python "$(dirname "$self")/device_lock_guard.py" hold "$lock"; }
  local guard_output=${CI_GUARD[0]-}
  if [ -z "$guard_output" ] || ! read -r ready <&"$guard_output" || [ "$ready" != locked ]; then
    echo "local_ci: failed to lock $lock" >&2
    return 1
  fi

  while IFS= read -r entry; do
    entry="$(cygpath -u "$entry" 2>/dev/null || printf '%s' "$entry")"
    case ":$PATH:" in *":$entry:"*) ;; *) PATH="$entry:$PATH" ;; esac
  done < <(git config --get-all hs.localCiPath || true)
  if [ -z "${DAYDREAM_DIR:-}" ] && [ -d "$(dirname "$main")/daydream" ]; then
    DAYDREAM_DIR="$(dirname "$main")/daydream"
    export DAYDREAM_DIR
  fi
  if [ -z "${EMSDK:-}" ] && [ -d "$(dirname "$main")/emsdk" ]; then
    EMSDK="$(dirname "$main")/emsdk"
    export EMSDK
  fi

  for sha in "${commits[@]}"; do
    sha="$(git rev-parse --verify --quiet "$sha^{commit}")" || {
      echo "local_ci: invalid commit argument" >&2
      return 2
    }
    if [ "${#jobs[@]}" -eq 0 ] && [ -f "$passed" ] && grep -qx "$sha" "$passed"; then
      echo "local_ci: $sha already passed local CI."
      continue
    fi
    prepare_owned_worktree "$main" "$dir" "$sha" hs-local-ci-owner local_ci
    git -C "$dir" clean -ffdq
    for env_dir in "$main/.pio/libdeps/"*/; do
      [ -d "$env_dir" ] || continue
      env_target="$dir/.pio/libdeps/$(basename "$env_dir")"
      if [ ! -d "$env_target" ]; then
        mkdir -p "$dir/.pio/libdeps"
        rm -rf "$dir/.pio/libdeps-copy"
        cp -r "$env_dir" "$dir/.pio/libdeps-copy"
        mv "$dir/.pio/libdeps-copy" "$env_target"
      fi
    done
    npm_stamp="$dir/build/local-ci/package-lock.blob"
    lock_blob="$(git rev-parse "$sha:package-lock.json")"
    if [ "$(cat "$npm_stamp" 2>/dev/null)" != "$lock_blob" ]; then
      rm -f "$npm_stamp"
      (cd "$dir" && npm ci --ignore-scripts --no-audit --no-fund)
      mkdir -p "$(dirname "$npm_stamp")"
      echo "$lock_blob" > "$npm_stamp"
    fi
    echo "local_ci: running local CI on $sha in $dir"
    start_group run_commit_jobs "$dir" "${jobs[@]}"
    wait "${pids[0]}"
    trap - INT TERM
    pids=()
    if [ "${#jobs[@]}" -eq 0 ]; then
      echo "$sha" >> "$passed"
    fi
  done
}

# Fails when <tip> adds a guard with no death case over the remote's <base>; a
# new branch, or a base this clone lacks, is measured from origin/master.
check_new_guards() {
  local tip=$1 base=$2
  case $base in *[!0]*) ;; *) base= ;; esac
  if [ -z "$base" ] || ! git cat-file -e "$base^{commit}" 2>/dev/null; then
    base="$(git merge-base "$tip" origin/master 2>/dev/null)" || {
      echo "Cannot compare new guards. Fetch the base with git fetch origin master:refs/remotes/origin/master and retry." >&2
      return 1
    }
  fi
  python tests/check_death_pins.py . --new-guards "$base" "$tip"
}

self="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
# shellcheck source=tools/owned_worktree.sh
. "$(dirname "$self")/owned_worktree.sh"
scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT
trap 'exit 143' TERM
cd "$(git rev-parse --show-toplevel)"

case "${1:-}" in
  --run-one) "$2" ;;
  --new-guards) check_new_guards "$2" "$3" ;;
  --list) table ;;
  --plan) default_jobs ;;
  --check) check_table ;;
  --commit) shift; run_commits "$@" ;;
  '')
    for job in "${MANUAL[@]}"; do echo "$job manual: run with local_ci.sh $job"; done
    mapfile -t all < <(default_jobs)
    HS_LOCAL_CI_DEFAULT=1 run_jobs "${all[@]}" ;;
  *) run_jobs "$@" ;;
esac
