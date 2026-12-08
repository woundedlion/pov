#!/usr/bin/env bash
# Compare render hashes between a base commit and the working tree: proves a
# refactor or performance change left every rendered pixel unchanged, or names
# the effects and presets it changed.
#
# usage: render_diff.sh [--report] <base> [build-dir] [cmake configure args...]
#   --report     hash only the render_hashes module (every roster effect at
#                every preset), print the changed renders grouped per effect,
#                and exit 0 after reporting render changes or unavailable
#                results. An invalid base or tooling error can exit nonzero.
#                Without --report, compare the run_tests modules that print
#                hashes.
#   <base>       commit to compare against, built in a dedicated worktree
#                (../temp/<repo>-render-diff, or HS_RENDER_DIFF_DIR)
#   [build-dir]  the working tree's test build (default build/tests),
#                configured with the tests preset when it has no cache yet
#   [cmake configure args...]  extra arguments for those configures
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
  local admin registered path
  if [ ! -e "$dir" ]; then
    git worktree add --quiet --detach "$dir" "$sha" || return 1
    admin=$(git -C "$dir" rev-parse --absolute-git-dir) || return 1
    printf '%s\n' "$dir" > "$admin/render-diff-owner"
    return
  fi

  registered=0
  while IFS= read -r -d '' path; do
    case "$path" in
      "worktree "*)
        if [ "$(realpath -m "${path#worktree }")" = "$dir" ]; then registered=1; fi;;
    esac
  done < <(git worktree list --porcelain -z)
  if [ "$registered" = 1 ] && [ "$dir" != "$(realpath "$main")" ] &&
      [[ "$(realpath "$root")/" != "$dir/"* ]] &&
      admin=$(git -C "$dir" rev-parse --absolute-git-dir) &&
      [ "$(realpath "$(dirname "$admin")")" = "$(realpath "$common/worktrees")" ] &&
      [ -f "$admin/gitdir" ] && [ "$(realpath "$(cat "$admin/gitdir")")" = "$dir/.git" ] &&
      [ -f "$admin/render-diff-owner" ] && [ "$(cat "$admin/render-diff-owner")" = "$dir" ]; then
    git -C "$dir" checkout --quiet --detach --force "$sha" &&
      git -C "$dir" clean -ffdq
    return
  fi
  echo "render_diff: refusing to reuse unowned checkout $dir" >&2
  return 1
}

# Configures (once) and builds the hash target of the tree at $1 in $2.
build_tree() {
  local log
  log="$scratch/build-$(basename "$1").log"
  if {
    { [ -f "$2/CMakeCache.txt" ] ||
      (cd "$1" && cmake --preset tests -B "$2" -DHS_INSTALL_GIT_HOOKS=OFF \
        "${configure_args[@]}"); } &&
      cmake --build "$2" --target "$target"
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

tools_dir="$(dirname "$(realpath "${BASH_SOURCE[0]//\\//}")")"
scratch="$(mktemp -d)"
lock="$dir.lock"
locked=0

release_base() {
  if [ "$locked" = 1 ]; then
    printf 'x' >&"$guard_input"
    wait "$guard_pid"
    locked=0
  fi
}

cleanup() {
  release_base || echo "render_diff: could not release $lock" >&2
  rm -rf "$scratch"
}

trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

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
    "$(cut -d' ' -f1 "$scratch/delta" | sort -u | wc -l | tr -d ' ') effect(s):"
  # One line per effect and kind, consecutive presets collapsed to ranges.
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
release_base || exit 3
if [ ! -s "$scratch/base" ]; then
  echo "render_diff: $base prints no render hashes; pick a newer base." >&2
  exit 2
fi
echo "render_diff: building the working tree in $tip_build"
build_tree "$root" "$tip_build" || exit 3
run_hashes "$tip_build" "$scratch/modules" > "$scratch/tip"
if diff -u --label "$base" --label "working tree" "$scratch/base" "$scratch/tip"; then
  echo "render_diff: $(wc -l < "$scratch/tip") render(s) unchanged."
else
  echo "render_diff: rendered pixels changed." >&2
  exit 1
fi
