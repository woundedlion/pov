#!/usr/bin/env bash
# Lint every tracked shell file, the git hooks, and composite-action run
# steps. xargs on an empty list exits 0, so the selection is asserted non-empty.
#
# usage: shellcheck_gate.sh
set -euo pipefail

if [ "$#" -ne 0 ]; then
  echo "usage: $0" >&2
  exit 2
fi

cd "$(git rev-parse --show-toplevel)"

scratch=$(mktemp -d)
tmp=$scratch/files
trap 'rm -rf -- "$scratch"' EXIT

git ls-files -z > "$scratch/tracked"
grep -zE '\.sh$|^\.githooks/' "$scratch/tracked" > "$tmp" || [[ $? == 1 ]]

if [ ! -s "$tmp" ]; then
  echo "no shell files selected -- the shell path list is broken"
  exit 1
fi

xargs -0 shellcheck -x < "$tmp"

git ls-files -z -- '.github/actions/*/action.yml' '.github/actions/*/action.yaml' > "$scratch/actions"
if [ ! -s "$scratch/actions" ]; then
  echo "no composite actions selected -- the action path list is broken" >&2
  exit 1
fi

while IFS= read -r -d '' action; do
  awk -v directory="$scratch" -v action="$action" '
    function finish() {
      if (!run_line) return
      if (shell !~ /^(bash|sh|dash|ksh)$/ || body !~ /[^[:space:]]/) {
        print action ":" run_line ": unsupported shell or empty run body" > "/dev/stderr"
        failed=1; exit 1
      }
      count++
      path=directory "/step-" count
      print body > path; close(path)
      print run_line, shell, path
    }
    active {
      if ($0 ~ /^[[:space:]]*$/) { body=body "\n"; next }
      match($0, /[^ ]/)
      if (RSTART - 1 > indent) {
        if (!body_indent) body_indent=RSTART
        body=body substr($0, body_indent) "\n"; next
      }
      active=0
    }
    /^[[:space:]]*-[[:space:]]/ {
      finish(); shell=""; body=""; run_line=0; active=0
    }
    /^[[:space:]]+(-[[:space:]]+)?shell:/ {
      shell=$0; sub(/^[[:space:]]+(-[[:space:]]+)?shell:[[:space:]]*/, "", shell)
      next
    }
    /^[[:space:]]+(-[[:space:]]+)?run:/ {
      if ($0 !~ /run: \|[-+]?[[:space:]]*$/) {
        print action ":" FNR ": unsupported run scalar; use a literal | block" > "/dev/stderr"
        failed=1; exit 1
      }
      match($0, /run:/); indent=RSTART - 1; body_indent=0; active=1; run_line=FNR
    }
    END {
      if (!failed) {
        finish()
        if (!count) {
          print action ": no run steps" > "/dev/stderr"
          exit 1
        }
      }
    }
  ' "$action" > "$tmp"
  while read -r line shell body; do
    if ! shellcheck -s "$shell" - < "$body"; then
      echo "$action:$line: run step failed shellcheck" >&2
      exit 1
    fi
  done < "$tmp"
done < "$scratch/actions"
