#!/bin/sh

# App Execution Alias stubs can resolve on PATH without running Python.
hs_find_python() {
  if [ -n "${HS_PYTHON:-}" ]; then
    set -- "$HS_PYTHON"
  else
    set -- python3 python
  fi
  for hs_python_candidate in "$@"; do
    if "$hs_python_candidate" --version >/dev/null 2>&1; then
      printf '%s\n' "$hs_python_candidate"
      return 0
    fi
  done
  if [ -n "${HS_PYTHON:-}" ]; then
    printf 'HS_PYTHON=%s does not run\n' "$HS_PYTHON" >&2
  fi
  return 1
}
