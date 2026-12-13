#!/usr/bin/env bash
# Build the API reference with the theme already applied.
set -euo pipefail

mkdir -p build/docs
doxygen "${1:-Doxyfile}"
