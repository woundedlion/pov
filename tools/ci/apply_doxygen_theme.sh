#!/usr/bin/env bash
# Fetch the pinned doxygen-awesome theme into .doxygen-awesome and append the
# theme settings to the supplied configuration path, defaulting to Doxyfile.
set -euo pipefail

config_path="${1:-Doxyfile}"
theme_sha="$("${HS_PYTHON:-python}" tools/build_pins.py doxygen-awesome)"
if [ ! -d .doxygen-awesome/.git ]; then
  git init -q .doxygen-awesome
fi
if ! git -C .doxygen-awesome cat-file -e "$theme_sha^{commit}" 2>/dev/null; then
  git -C .doxygen-awesome fetch -q --depth 1 https://github.com/jothepro/doxygen-awesome-css.git "$theme_sha"
fi
git -C .doxygen-awesome checkout -q "$theme_sha"
cat docs/doxygen-theme.cfg >> "$config_path"
