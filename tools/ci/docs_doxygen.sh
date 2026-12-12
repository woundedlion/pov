#!/usr/bin/env bash
# Build the API reference and enforce documentation coverage. Expects the
# theme applied to Doxyfile.
set -euo pipefail

coverage_args=()
if [ "${1:-}" = --source-only ]; then
  coverage_args=(--source-only)
else
  mkdir -p build/docs
  doxygen "${1:-Doxyfile}"
fi
python tools/doc_coverage.py "${coverage_args[@]}"
python tools/doc_coverage.py "${coverage_args[@]}" --allowlist tools/ci/doc_coverage_tests_allowlist.txt tests tools
