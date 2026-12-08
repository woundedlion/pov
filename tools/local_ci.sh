#!/usr/bin/env bash
# Run every CI job this machine can run; each lane stops at its first failure. Each
# job calls the same commands as its .github/workflows/ci.yml job; a local-only
# job has no ci.yml job, so this run is its only gate.
#
# usage: local_ci.sh                  every local job but the manual ones, in
#                                     this clean checkout
#        local_ci.sh <job>...         the named jobs in this clean checkout
#        local_ci.sh --commit <sha>... [-- <job>...]
#                                     default or named jobs on each commit,
#                                     in the dedicated local-CI worktree
#        local_ci.sh --new-guards <tip> <remote-sha>
#                                     new guards in the pushed range need a
#                                     death case (pre-push)
#        local_ci.sh --list           the job table
#        local_ci.sh --check          verify the table names every ci.yml job
set -euo pipefail

# ci.yml job | the function that runs it here, or "skip: <reason>"
JOBS='
lint|job_lint
clang-format|job_clang_format
license-headers|job_license_headers
docs-markdown|job_docs_markdown
docs-images|job_docs_images
lut-provenance|job_lut_provenance
reaction-graph-provenance|job_reaction_graph_provenance
gamut-lut-provenance|job_gamut_lut_provenance
patterns-provenance|job_patterns_provenance
screenshot-gallery|job_screenshot_gallery
python-tests|job_python_tests
scripts-unit-tests|job_scripts_unit_tests
windows-tests|job_windows_tests
srgb-decode-provenance|job_srgb_decode_provenance
optimized-tests|job_optimized_tests
wasm|job_wasm
teensy-size|job_teensy_size
teensy-warnings|job_teensy_warnings
pcb-tests|job_pcb_tests
docs-doxygen|job_docs_doxygen
sanitizers|skip: ASan and UBSan runtimes are Linux-only here. windows-tests covers standalone test headers
thread-sanitizer|job_thread_sanitizer
code-coverage|skip: the emsdk LLVM has no Windows profile runtime
render-hash-report|skip: report only; render_diff.sh --report compares a commit with its parent
'

# Table jobs with no ci.yml job.
LOCAL_ONLY=(windows-tests)

# Jobs a default run skips; name them to run them. Their failures are rare and
# almost always shared with a job the default run keeps (warnings are errors in
# every build), and ci.yml runs them on every push.
MANUAL=(optimized-tests wasm teensy-warnings)

# Lanes that run beside the other jobs, each one's jobs in order; jobs that
# share a build tree share a lane.
LANES=('windows-tests srgb-decode-provenance thread-sanitizer' 'python-tests')

# Live processes, not cores or memory, exhaust the Windows desktop heap, after
# which new processes fail with 0xc0000142; the lanes cap their fan-out.
export CMAKE_BUILD_PARALLEL_LEVEL="${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
export HS_PYTHON_TEST_WORKERS="${HS_PYTHON_TEST_WORKERS:-4}"

# Paths whose change runs the local Python suites; ci.yml runs them always.
PYTHON_INPUTS='[.]py$|^tools/|^hardware/|^[.]githooks/|^[.]github/|^requirements/|^core/|^targets/|^effects/|^workbench/|^tests/|^scripts/(check_profiles|effect_roster|exit)[.]mjs$|^ruff[.]toml$|^justfile$|^platformio[.]ini$|^CMakeLists[.]txt$|^README[.]md$|^CONTRIBUTING[.]md$|^LICENSE$|^[.]gitignore$|^cmake/|^Doxyfile$|^[.]clang-format$'

job_lint() { just lint; }
job_clang_format() { just clang-format; }
job_license_headers() { python tools/license_check.py; }
checkout_path() {
  local path=$1
  [ -n "$path" ] || return 1
  if command -v cygpath >/dev/null 2>&1; then
    path="$(cygpath -au -- "$path")" || return 1
  fi
  realpath -m -- "$path"
}
prepare_checkout() {
  local repo=$1 target revision=$3 owner=$4 admin common root entry registered=0
  target="$(checkout_path "$2")" || return 1
  common="$(checkout_path "$(git -C "$repo" rev-parse --path-format=absolute --git-common-dir)")" || return 1
  root="$(checkout_path "$(git -C "$repo" rev-parse --show-toplevel)")" || return 1
  if [ ! -e "$target" ] && [ ! -L "$target" ]; then
    git -C "$repo" worktree add --quiet --detach "$target" "$revision" || return 1
    admin="$(git -C "$target" rev-parse --absolute-git-dir)" || return 1
    printf '%s\n' "$target" > "$admin/$owner"
    return
  fi
  while IFS= read -r -d '' entry; do
    if [[ "$entry" == 'worktree '* ]] && [ "$(checkout_path "${entry#worktree }")" = "$target" ]; then
      registered=1
    fi
  done < <(git -C "$repo" worktree list --porcelain -z)
  if [ "$registered" != 1 ] || [[ "$root/" == "$target/"* ]] ||
     [ "$target" = "$(dirname "$common")" ] ||
     ! admin="$(git -C "$target" rev-parse --absolute-git-dir)" ||
     [ "$(checkout_path "$(dirname "$admin")")" != "$common/worktrees" ] ||
     [ ! -f "$admin/gitdir" ] || [ "$(checkout_path "$(cat "$admin/gitdir")")" != "$target/.git" ] ||
     [ ! -f "$admin/$owner" ] || [ "$(checkout_path "$(cat "$admin/$owner")")" != "$target" ]; then
    echo "local_ci: refusing to reuse unowned checkout $target" >&2
    return 1
  fi
  git -C "$target" checkout --quiet --detach --force "$revision"
}

# CI checks the docs against daydream at the revision build_pins.py pins.
job_docs_markdown() {
  local daydream="${DAYDREAM_DIR:-../daydream}" target="$PWD/build/local-ci/daydream" pin
  pin="$(python tools/build_pins.py daydream)"
  prepare_checkout "$daydream" "$target" "$pin" hs-local-ci-docs-owner
  bash tools/ci/docs_markdown.sh "$target"
}
job_docs_images() { python tools/docs_images.py; }
job_lut_provenance() { bash tools/ci/lut_provenance.sh; }
job_reaction_graph_provenance() { bash tools/ci/reaction_graph_provenance.sh; }
job_gamut_lut_provenance() { python tools/gen_gamut_lut.py --check; }
job_patterns_provenance() { bash tools/ci/patterns_provenance.sh; }
job_screenshot_gallery() { bash tools/ci/screenshot_gallery.sh; }
job_python_tests() {
  if unchanged_since_origin "$PYTHON_INPUTS"; then
    echo "No Python suite inputs changed since origin/master; skipping."
    return 0
  fi
  # The PCB suite runs as its own job.
  bash tools/ci/python_tests.sh --exclude hardware/phantasm/gen/tests
}
job_scripts_unit_tests() { bash tools/ci/scripts_tests.sh; }
job_windows_tests() { bash tools/ci/native_suite.sh --exclude-generated; }
# TSan is Linux-only here; windows-tests compiles the excluded targets, so the
# physical display plot/scan run is the job's remaining step.
job_thread_sanitizer() { bash tools/ci/p1_plot_scan.sh; }
job_srgb_decode_provenance() { bash tools/ci/srgb_decode_provenance.sh; }
# fastmath stays in CI: fast-math codegen differs between this toolchain and
# Linux clang, so its bit-exact results here do not predict CI's.
job_optimized_tests() {
  local flavor
  for flavor in ieee ndebug-death; do
    HS_CI_BUILD_DIR="build/optimized-$flavor" bash tools/ci/optimized.sh "$flavor"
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
  case " ${HS_LOCAL_CI_JOBS:-} " in
    *" teensy-warnings "*) bash tools/ci/teensy_size.sh ;;
    *) bash tools/ci/teensy_size.sh "$PWD/build/local-ci/pio" ;;
  esac
}
job_teensy_warnings() { bash tools/ci/teensy_warnings.sh; }
# Mirrors ci.yml: the suite runs only when the commit changes a PCB input.
job_pcb_tests() {
  # shellcheck source=tools/ci/common.sh
  . tools/ci/common.sh
  if unchanged_since_origin "$PCB_INPUTS"; then
    echo "No PCB inputs changed since origin/master; skipping the PCB suite."
    return 0
  fi
  export KICAD_CONFIG_HOME="$PWD/build/local-ci/kicad-config"
  python tools/ci/kicad_config.py "$KICAD_CONFIG_HOME"
  python tools/run_python_tests.py --suite hardware/phantasm/gen/tests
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

# True when no path matching the extended regex changed between HEAD and its
# merge base with origin/master; false when there is no such base or the diff
# fails.
unchanged_since_origin() {
  local base changed
  base="$(git merge-base HEAD origin/master 2>/dev/null)" || return 1
  changed="$(git diff --name-only --no-renames "$base" HEAD)" || return 1
  ! grep -E "$1" <<<"$changed" >/dev/null
}

table() { printf '%s\n' "$JOBS" | sed '/^$/d'; }
runner_of() { table | awk -F'|' -v job="$1" '$1 == job { print $2 }'; }

check_table() {
  local workflow="${HS_CI_WORKFLOW:-.github/workflows/ci.yml}" missing extra
  # shellcheck source=tools/ci/common.sh
  . tools/ci/common.sh
  ci_job_keys "$workflow" | grep -vx ci-green | sort > "$scratch/workflow-jobs"
  [ -s "$scratch/workflow-jobs" ] || { echo "local_ci: no jobs parsed from $workflow" >&2; return 1; }
  table | cut -d'|' -f1 | sort > "$scratch/table-jobs"
  missing="$(comm -23 "$scratch/workflow-jobs" "$scratch/table-jobs")"
  extra="$(comm -13 "$scratch/workflow-jobs" "$scratch/table-jobs" \
    | grep -vxF -f <(printf '%s\n' "${LOCAL_ONLY[@]}") || true)"
  [ -z "$missing" ] || echo "local_ci: ci.yml jobs with no local runner or skip reason: $missing" >&2
  [ -z "$extra" ] || echo "local_ci: table jobs absent from ci.yml: $extra" >&2
  [ -z "$missing$extra" ]
}

run_jobs() {
  local logs="build/local-ci/logs" job
  for job in "$@"; do
    [ -n "$(runner_of "$job")" ] || { echo "local_ci: unknown job $job" >&2; return 2; }
  done
  if [ -n "$(git status --porcelain)" ]; then
    echo "local_ci: the checkout has uncommitted changes; run it on a clean commit." >&2
    return 1
  fi
  check_table
  export HS_LOCAL_CI_JOBS="$*"
  mkdir -p "$logs"
  table | grep '|skip:' | sed 's/|skip: */ skipped: /' || true
  local lane laned=" " jobs pids=() pid rest=() status=0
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
      run_lane "$logs" "${jobs[@]}" &
      pids+=("$!")
    fi
  done
  for job in "$@"; do
    case "$laned" in *" $job "*) ;; *) rest+=("$job") ;; esac
  done
  run_lane "$logs" "${rest[@]}" || status=1
  for pid in "${pids[@]}"; do
    wait "$pid" || status=1
  done
  [ "$status" = 0 ] || return 1
  echo "local CI passed at $(git rev-parse --short HEAD)."
}

# Runs jobs in order, stopping at the first failure.
run_lane() {
  local logs=$1 job runner start
  shift
  for job in "$@"; do
    runner="$(runner_of "$job")"
    case "$runner" in skip:*) continue ;; esac
    start=$SECONDS
    # A separate process keeps errexit live inside the job function.
    if bash "$self" --run-one "$runner" > "$logs/$job.log" 2>&1; then
      echo "PASS $job ($((SECONDS - start)) s)"
    else
      echo "FAIL $job ($((SECONDS - start)) s); log: $PWD/$logs/$job.log"
      tail -n 60 "$logs/$job.log"
      return 1
    fi
  done
}

# Prepares the dedicated worktree for each commit and runs the commit's own copy
# of this script there. Only full runs use the passed-commit record.
run_commits() {
  local common main dir passed sha entry npm_stamp lock_blob env_dir job
  local commits=() jobs=()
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
  for job in "${jobs[@]}"; do
    [ -n "$(runner_of "$job")" ] || { echo "local_ci: unknown job $job" >&2; return 2; }
  done
  common="$(git rev-parse --path-format=absolute --git-common-dir)"
  main="$(dirname "$common")"
  dir="${HS_LOCAL_CI_DIR:-$(dirname "$main")/temp/$(basename "$main")-local-ci}"
  lock="$common/hs-local-ci.lock"
  passed="$common/hs-local-ci-passed"
  local ready
  coproc CI_GUARD { exec python "$(dirname "$self")/device_lock_guard.py" hold "$lock"; }
  if ! read -r ready <&"${CI_GUARD[0]}" || [ "$ready" != locked ]; then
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
    prepare_checkout "$main" "$dir" "$sha" hs-local-ci-owner
    git -C "$dir" clean -ffdq
    for env_dir in "$main/.pio/libdeps/"*/; do
      [ -d "$env_dir" ] || continue
      if [ ! -d "$dir/.pio/libdeps/$(basename "$env_dir")" ]; then
        mkdir -p "$dir/.pio/libdeps"
        cp -r "$env_dir" "$dir/.pio/libdeps/"
      fi
    done
    npm_stamp="$dir/build/local-ci/package-lock.blob"
    lock_blob="$(git rev-parse "$sha:package-lock.json")"
    if [ "$(cat "$npm_stamp" 2>/dev/null)" != "$lock_blob" ]; then
      (cd "$dir" && npm ci --no-audit --no-fund)
      mkdir -p "$(dirname "$npm_stamp")"
      echo "$lock_blob" > "$npm_stamp"
    fi
    echo "local_ci: running local CI on $sha in $dir"
    (cd "$dir" && bash tools/local_ci.sh "${jobs[@]}")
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
    base="$(git merge-base "$tip" origin/master 2>/dev/null)" || return 0
  fi
  python tests/check_death_pins.py . --new-guards "$base" "$tip"
}

self="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT
cd "$(git rev-parse --show-toplevel)"

case "${1:-}" in
  --run-one) "$2" ;;
  --new-guards) check_new_guards "$2" "$3" ;;
  --list) table ;;
  --check) check_table ;;
  --commit) shift; run_commits "$@" ;;
  '')
    for job in "${MANUAL[@]}"; do echo "$job manual: run with local_ci.sh $job"; done
    mapfile -t all < <(table | cut -d'|' -f1 | grep -vxF -f <(printf '%s\n' "${MANUAL[@]}"))
    run_jobs "${all[@]}" ;;
  *) run_jobs "$@" ;;
esac
