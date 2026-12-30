#!/usr/bin/env bash
# Compare render hashes between a base commit and the working tree, and name the
# renders that changed.
#
# usage: render_diff.sh [--report] <base> [build-dir] [cmake configure args...]
#   --report     hash only the render_hashes module (every roster effect at
#                every preset), print the changed renders grouped per effect,
#                and exit 0 after reporting render changes or unavailable
#                results. An invalid base or tooling error can exit nonzero.
#                Without --report, compare the run_tests modules that print
#                hashes, and render_hashes when the base has it.
#   <base>       commit to compare against, built in a dedicated worktree
#                (../temp/<repo>-render-diff, or HS_RENDER_DIFF_DIR)
#   [build-dir]  the working tree's test build (default build/tests),
#                use a separate build directory for different configure args
#   [cmake configure args...]  extra arguments for both test configurations
# Without --report: exits 0 when every hash matches, 1 when any differs,
# 2 when the base prints no render hashes, and 3 on a usage error,
# unresolvable base, tool setup, checkout, build, module listing, or hash-run
# failure.
# Modules the base lacks are skipped.
set -euo pipefail

usage="usage: render_diff.sh [--report] <base> [build-dir] [cmake configure args...]"
report=0
if [ "${1:-}" = --report ]; then
  report=1
  shift
fi
if [ $# -eq 0 ]; then
  echo "$usage" >&2
  exit 3
fi
base=$1
shift
sha="$(git rev-parse --verify --quiet --end-of-options "$base^{commit}")" || {
  echo "render_diff: unknown base $base" >&2
  exit 3
}
build_arg=build/tests
if [ $# -gt 0 ] && [ "${1#-}" = "$1" ]; then
  build_arg="$1"
  shift
fi
configure_args=("$@")
root="$(git rev-parse --show-toplevel)"
tip_build="$(cd "$root" && realpath -m "$build_arg")"
common="$(git rev-parse --path-format=absolute --git-common-dir)"
main="$(dirname "$common")"
dir="$(realpath -m "${HS_RENDER_DIFF_DIR:-$(dirname "$main")/temp/$(basename "$main")-render-diff}")"

if [ "$report" = 1 ]; then
  target=test_render_hashes
  modules=(render_hashes)
else
  target=run_tests
  modules=(plot_parity hyper_lattice composed_effect shader_chain effects)
fi

if [ "$report" = 1 ] && ! git cat-file -e "$sha:tests/test_render_hashes.h" 2>/dev/null; then
  echo "render_diff: base has no render hashes ($base predates the render_hashes module)."
  exit 0
fi

checkout_base() {
  local reuse=
  if [ -e "$dir" ] || [ -L "$dir" ]; then
    reuse=1
  fi
  prepare_owned_worktree "$root" "$dir" "$sha" render-diff-owner render_diff || return 1
  [ -z "$reuse" ] || git -C "$dir" clean -ffdq
}

configure_args_match() {
  local stamp="$1/.hs-render-diff-configure-args"
  if [ -f "$stamp" ]; then
    cmp -s "$stamp" "$scratch/configure-args"
  else
    [ ! -s "$scratch/configure-args" ]
  fi
}

check_tip_cache() {
  if [ -f "$tip_build/CMakeCache.txt" ] && ! configure_args_match "$tip_build"; then
    echo "render_diff: configure arguments differ for $tip_build; use a separate [build-dir]." >&2
    return 1
  fi
}

configure_tree() {
  local src=$1 build=$2 stamp pending fresh=()
  if [ -f "$build/CMakeCache.txt" ]; then
    configure_args_match "$build" && return 0
    if [ "$src" != "$dir" ]; then
      check_tip_cache
      return
    fi
    fresh=(--fresh)
  fi
  stamp="$build/.hs-render-diff-configure-args"
  mkdir -p "$build" && printf 'configuration pending\n' > "$stamp" || return 1
  if ! (cd "$src" && cmake "${fresh[@]}" --preset tests -B "$build" -DHS_INSTALL_GIT_HOOKS=OFF \
    "${configure_args[@]}"); then
    rm -f "$build/CMakeCache.txt"
    return 1
  fi
  pending=$(mktemp "$stamp.XXXXXX") || return 1
  if ! cp "$scratch/configure-args" "$pending" || ! mv -f "$pending" "$stamp"; then
    rm -f "$pending" "$build/CMakeCache.txt"
    return 1
  fi
}

# Configures and builds the hash target of the tree at $1 in $2.
build_tree() {
  local log
  log="$scratch/build-$(basename "$1").log"
  if {
    configure_tree "$1" "$2" && cmake --build "$2" --target "$target"
  } >"$log" 2>&1; then
    return 0
  fi
  tail -n 60 "$log" >&2
  return 3
}

# Prints the render-hash lines of the build at $1 for every module the
# module list in $2 names.
run_hashes() {
  local module
  for module in "${modules[@]}"; do
    grep -qx "  $module" "$2" || continue
    if ! HS_PRINT_RENDER_HASHES=1 "$1/tests/$target" "$module" > "$scratch/module-output"; then
      cat "$scratch/module-output" >&2
      echo "render_diff: $module failed" >&2
      return 3
    fi
    sed -n '/^render-hash /p' "$scratch/module-output" || return 3
  done
}

# Builds the roster renders of the tree at $1 in $2 and appends their hash lines
# to $3. The locals are the target and module build_tree and run_hashes read.
hash_roster() {
  local target=test_render_hashes modules=(render_hashes)
  build_tree "$1" "$2" || return 3
  if ! "$2/tests/$target" --list > "$scratch/roster-modules"; then
    echo "render_diff: listing $target modules failed" >&2
    return 3
  fi
  run_hashes "$2" "$scratch/roster-modules" >> "$3"
}

tools_dir="$(dirname "$(realpath "${BASH_SOURCE[0]//\\//}")")"
scratch="$(mktemp -d)"
lock="$dir.lock"
locked=0

release_base() {
  [ "$locked" = 1 ] || return 0
  locked=0
  exec {guard_input}>&-
  if ! wait "$guard_pid"; then
    echo "render_diff: could not release $lock" >&2
    return 1
  fi
}

cleanup() {
  release_base || :
  rm -rf "$scratch"
}

trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

: > "$scratch/configure-args"
if [ "${#configure_args[@]}" -gt 0 ]; then
  printf '%s\0' "${configure_args[@]}" > "$scratch/configure-args"
fi
check_tip_cache || exit 3

claim_base() {
  local ready
  coproc RENDER_GUARD { exec "$python" "$tools_dir/device_lock_guard.py" try-hold "$lock"; }
  local guard_output=${RENDER_GUARD[0]-}
  if [ -z "$guard_output" ] || ! read -r ready <&"$guard_output" || [ "$ready" != locked ]; then
    echo "render_diff: could not acquire base checkout lock ($lock)" >&2
    return 1
  fi
  guard_input=${RENDER_GUARD[1]} guard_pid=$RENDER_GUARD_PID
  locked=1
}

# shellcheck source=tools/owned_worktree.sh
. "$tools_dir/owned_worktree.sh"
# shellcheck source=tools/find_python.sh
. "$tools_dir/find_python.sh"
python="$(hs_find_python)" || { echo "render_diff: Python is required" >&2; exit 3; }
mkdir -p "$(dirname "$dir")"

if [ "$report" = 1 ]; then
  for side in base tip; do
    if [ "$side" = base ]; then
      src="$dir" build="$dir/build/tests" label="$base"
      if ! claim_base || ! checkout_base; then
        echo "render_diff: checking out $base failed; no report."
        exit 0
      fi
    else
      src="$root" build="$tip_build" label="the working tree"
    fi
    if ! build_tree "$src" "$build" ||
        ! "$build/tests/$target" --list > "$scratch/$side.modules" ||
        ! run_hashes "$build" "$scratch/$side.modules" > "$scratch/$side"; then
      echo "render_diff: building or running $label failed; no report."
      exit 0
    fi
    if [ "$side" = base ]; then release_base || exit 3; fi
    # "<effect> <preset> <hash>" rows.
    sed -E 's/^render-hash ([^ ]+) p([0-9]+)=([0-9a-f]+)$/\1 \2 \3/' "$scratch/$side" |
      sort -k1,1 -k2,2n > "$scratch/$side.rows"
  done
  if [ ! -s "$scratch/base.rows" ]; then
    echo "render_diff: base has no render hashes ($base printed none)."
    exit 0
  fi
  awk '
    NR == FNR { base[$1 " " $2] = $3; next }
    {
      key = $1 " " $2
      if (!(key in base)) print $1, $2, "new"
      else if (base[key] != $3) print $1, $2, "changed"
      delete base[key]
    }
    END { for (key in base) print key, "removed" }
  ' "$scratch/base.rows" "$scratch/tip.rows" | sort -k1,1 -k3,3 -k2,2n > "$scratch/delta"
  total="$(cut -d' ' -f1,2 "$scratch/base.rows" "$scratch/tip.rows" |
    sort -u | wc -l | tr -d ' ')"
  if [ ! -s "$scratch/delta" ]; then
    echo "render_diff: no pixel changes across $total renders."
    exit 0
  fi
  echo "render_diff: $(wc -l < "$scratch/delta" | tr -d ' ') of $total renders differ in" \
    "$(cut -d' ' -f1 "$scratch/delta" | sed 's,/timed$,,' | sort -u | wc -l | tr -d ' ') effect(s):"
  # One line per effect, route and kind, consecutive presets collapsed to ranges.
  awk '
    function flush(   out, i, lo, hi) {
      if (n == 0) return
      out = ""
      for (i = 1; i <= n; i++) {
        lo = presets[i]
        hi = lo
        while (i < n && presets[i + 1] == hi + 1) hi = presets[++i]
        out = out (out == "" ? "" : ", ") "p" lo (hi > lo ? "-p" hi : "")
      }
      print "  " effect " " out (kind == "changed" ? "" : " (" kind ")")
      n = 0
    }
    $1 != effect || $3 != kind { flush(); effect = $1; kind = $3 }
    { presets[++n] = $2 }
    END { flush() }
  ' "$scratch/delta"
  exit 0
fi

claim_base || exit 3
checkout_base || exit 3
echo "render_diff: building $base ($sha) in $dir"
build_tree "$dir" "$dir/build/tests" || exit 3
if ! "$dir/build/tests/tests/run_tests" --list > "$scratch/modules"; then
  echo "render_diff: listing $base modules failed" >&2
  exit 3
fi
run_hashes "$dir/build/tests" "$scratch/modules" > "$scratch/base"
roster=0
if git cat-file -e "$sha:tests/test_render_hashes.h" 2>/dev/null; then
  roster=1
  hash_roster "$dir" "$dir/build/tests" "$scratch/base" || exit 3
fi
release_base || exit 3
if [ ! -s "$scratch/base" ]; then
  echo "render_diff: $base prints no render hashes; pick a newer base." >&2
  exit 2
fi
echo "render_diff: building the working tree in $tip_build"
build_tree "$root" "$tip_build" || exit 3
run_hashes "$tip_build" "$scratch/modules" > "$scratch/tip"
if [ "$roster" = 1 ]; then
  hash_roster "$root" "$tip_build" "$scratch/tip" || exit 3
  if ! grep -q '^render-hash [^ ]*/timed ' "$scratch/base"; then
    echo "render_diff: $base hashes no column-time renders; comparing without them."
    sed -i '/^render-hash [^ ]*\/timed /d' "$scratch/tip"
  fi
fi
if diff -u --label "$base" --label "working tree" "$scratch/base" "$scratch/tip"; then
  echo "render_diff: $(wc -l < "$scratch/tip") render(s) unchanged."
else
  status=$?
  if [ "$status" -ne 1 ]; then
    echo "render_diff: diff failed (status $status)." >&2
    exit 3
  fi
  echo "render_diff: rendered pixels changed." >&2
  exit 1
fi
