# Holosphere build tasks — thin wrappers over the canonical CMake presets
# (CMakePresets.json). Run `just` with no arguments (or `just --list`) to see
# the available recipes.
#
# WASM recipes load the SDK from EMSDK or the sibling ../emsdk checkout.

# On Windows every recipe runs under cmd.exe.
set windows-shell := ["cmd", "/c"]
daydream_dir := env_var_or_default("DAYDREAM_DIR", "../daydream")

# just hands cmd a recipe's literal double quotes as \", which reach the program
# as part of the argument. Windows recipes quote the daydream paths through cmd
# variable expansion instead.
export quoted_daydream_dir := '"' + daydream_dir + '"'
export quoted_daydream_module := '"' + daydream_dir + '/generated/holosphere_wasm.js"'
daydream_dir_arg := if os_family() == "windows" { "%quoted_daydream_dir%" } else { quoted_daydream_dir }
daydream_module_arg := if os_family() == "windows" { "%quoted_daydream_module%" } else { quoted_daydream_module }

# Python interpreter for every recipe that runs one; HS_PYTHON overrides.
export HS_PYTHON := env_var_or_default("HS_PYTHON", if os_family() == "windows" { "python" } else { "python3" })
export quoted_py := '"' + HS_PYTHON + '"'
python_command := if os_family() == "windows" { "%quoted_py%" } else { quoted_py }

emsdk_dir := env_var_or_default("EMSDK", absolute_path("../emsdk"))
export EMSDK_QUIET := "1"
export quoted_emsdk_env := '"' + emsdk_dir + '/emsdk_env.bat"'
wasm_command := if os_family() == "windows" { "call %quoted_emsdk_env% >nul && " } else { 'cd "' + emsdk_dir + '" && . ./emsdk_env.sh >/dev/null && cd "$OLDPWD" && ' }

# Show the available recipes when run with no arguments.
default:
    @just --list

# Install the pinned Python tools and Node dependencies.
setup:
    {{ python_command }} -m pip install --require-hashes -r requirements/dev.txt
    {{ python_command }} tools/build_pins.py --check-tool node
    npm ci --ignore-scripts

# WASM release build of the simulator module (daydream).
build:
    {{ wasm_command }}{{ python_command }} tools/build_pins.py --check-tool emsdk
    {{ python_command }} tools/build_pins.py --check-tool cmake
    {{ wasm_command }}cmake --preset wasm-release -DHS_WASM_DEV_BINDINGS=OFF -DDAYDREAM_DIR={{ daydream_dir_arg }}
    {{ wasm_command }}cmake --build --preset wasm-release

# WASM debug build (-O0 -g -sASSERTIONS, 64 KB stack).
build-debug:
    {{ wasm_command }}{{ python_command }} tools/build_pins.py --check-tool emsdk
    {{ python_command }} tools/build_pins.py --check-tool cmake
    {{ wasm_command }}cmake --preset wasm-debug -DHS_WASM_DEV_BINDINGS=ON
    {{ wasm_command }}cmake --build --preset wasm-debug

# Build and smoke-test the WASM engine.
smoke: build
    {{ python_command }} tools/build_pins.py --check-tool node
    node scripts/wasm_smoke.mjs

# Build and smoke-test the WASM debug engine with development bindings.
smoke-debug $WASM_SMOKE_STACK_CEILING="6144": build-debug
    {{ python_command }} tools/build_pins.py --check-tool node
    node scripts/wasm_smoke.mjs build/wasm-debug/holosphere_wasm.js

# Capture the effect gallery with headless Chromium.
screenshots:
    node scripts/capture_screenshots.mjs

# Build and run the native suite over the configured smoke window.
test $HS_SMOKE_FRAMES="120" $HS_SKIPS_ARE_ERRORS="1" $HS_BUFFER_FREE_WATCHDOG_US="30000000":
    {{ python_command }} tools/build_pins.py --check-tool cmake
    cmake --preset tests
    cmake --build --preset tests
    cmake --build --preset tests --target excluded_targets
    ctest --preset tests

# Build a dependency-local native runner and run its selected modules.
test-target target *modules:
    {{ python_command }} tools/build_pins.py --check-tool cmake
    cmake --preset tests
    cmake --build --preset tests --target test_{{ target }}
    cmake -E env HS_BUFFER_FREE_WATCHDOG_US=30000000 build/tests/tests/test_{{ target }}{{ if os_family() == "windows" { ".exe" } else { "" } }} {{ modules }}

# Print the Phantasm playlist with effect durations and total show runtime.
showlength:
    @cmake --preset tests 1>&2
    @cmake --build --preset tests --target showlength -- --quiet 1>&2
    @cmake -E env build/tests/showlength{{ if os_family() == "windows" { ".exe" } else { "" } }}

# Normalize CRLF working copies without changing the index or discarding edits.
normalize-eol:
    bash tools/eol_gate.sh --fix-worktree

# Run the shared local and CI lint checks.
lint:
    {{ python_command }} tools/build_pins.py --check-tool just
    just --fmt --check
    bash tools/whitespace_gate.sh
    {{ python_command }} tools/encoding_check.py
    bash tools/eol_gate.sh
    {{ python_command }} tools/include_paths.py
    {{ python_command }} tools/build_pins.py --check-tool ruff
    bash tools/ruff_selection_guard.sh
    ruff check --no-cache .
    bash tools/eslint_selection_guard.sh
    npm run lint
    {{ python_command }} tools/build_pins.py --check-tool shellcheck
    bash tools/shellcheck_gate.sh
    bash tools/profile_sweep.sh check
    {{ python_command }} tools/build_pins.py --check-tool actionlint
    actionlint -shellcheck shellcheck

# Check formatting of all tracked first-party C++ sources.
clang-format:
    {{ python_command }} tools/build_pins.py --check-tool clang-format
    bash tools/clang_format_gate.sh

# Check license headers on tracked C/C++ sources.
license-headers:
    {{ python_command }} tools/license_check.py

# Check the committed gamut LUT against its pinned generator.
gamut-lut:
    {{ python_command }} tools/build_pins.py --check-tool numpy
    {{ python_command }} tools/gen_gamut_lut.py --check

# Build every firmware environment and check first-party warnings.
teensy-warnings:
    {{ python_command }} tools/build_pins.py --check-tool platformio
    bash tools/ci/teensy_warnings.sh

# Regenerate documentation maps and derived reference data.
docs-sync:
    {{ python_command }} tools/docs_check.py --sync --auto-checkout

# Validate tracked Markdown, image references, and build pins.
docs-check:
    {{ python_command }} tools/docs_check.py --auto-checkout
    {{ python_command }} tools/docs_images.py
    {{ python_command }} tools/build_pins.py --check

# Fail on any Doxygen input symbol without a documentation comment.
docs-coverage:
    {{ python_command }} tools/build_pins.py --check-tool doxygen
    {{ python_command }} tools/doc_coverage.py
    {{ python_command }} tools/doc_coverage.py --allowlist tools/ci/doc_coverage_tests_allowlist.txt tests tools

# Build the themed Doxygen API reference.
docs: docs-check _doxyfile-local
    {{ python_command }} tools/build_pins.py --check-tool doxygen
    cmake -E make_directory build/docs
    doxygen Doxyfile.local
    {{ python_command }} tools/docs_images.py --stage

# Synthesize the local Doxygen configuration with the pinned theme.
_doxyfile-local:
    cmake -E copy Doxyfile Doxyfile.local
    bash tools/ci/apply_doxygen_theme.sh Doxyfile.local
    {{ python_command }} tools/doc_coverage.py --linker-filter >> Doxyfile.local

# Build, smoke-test, and install WASM into ../daydream.
install: smoke
    {{ wasm_command }}cmake --build --preset wasm-release-install
    node scripts/wasm_smoke.mjs {{ daydream_module_arg }}

# Windows only: build and flash the bench image under the per-board device lock.
bench:
    bash tools/upload_one.sh bench

# Build all firmware environments and check size budgets.
teensy-size:
    {{ python_command }} tools/build_pins.py --check-tool platformio
    bash tools/device_lock.sh tree {{ python_command }} tools/teensy_size_table.py --record-trail

# All tracked Python unit suites.
python-test:
    {{ python_command }} tools/run_python_tests.py

# Python tests, routed candidate provenance, and PCB metadata.
python-ci:
    bash tools/ci/python_tests.sh

# Windows only: capture one authored slot on the full Phantasm image.
profile effect="DisplacementField" timeout="3600":
    bash tools/profile_one.sh {{ effect }} {{ timeout }}

# Compare and refine layouts from verified full and focused captures.
layout-campaign *args:
    {{ python_command }} tools/layout_campaign.py {{ args }}

# Run or resume the checkpointed Phantasm flash layout optimization workflow.
optimize-layout *args:
    {{ python_command }} tools/layout_pipeline.py {{ args }}

# Export fabrication files from the committed routed board.
pcb:
    {{ python_command }} hardware/phantasm/gen/fab.py

# Validate generated color lookup tables.
color-lut-check:
    {{ python_command }} tools/build_pins.py --check-tool clang-format
    bash tools/ci/lut_provenance.sh

# Validate the generated reaction graph.
reaction-graph-check:
    bash tools/ci/reaction_graph_provenance.sh

# Validate the generated sRGB decoder tables.
srgb-decode-check:
    {{ python_command }} tools/build_pins.py --check-tool cmake
    bash tools/ci/srgb_decode_provenance.sh

# Validate promoted shader document provenance.
patterns-check:
    bash tools/ci/patterns_provenance.sh

# Run the Node tooling suite.
scripts-test:
    npm test

# Validate the committed screenshot gallery.
gallery-check:
    node scripts/check_screenshots.mjs

# Validate the profile archive against the effect roster.
profiles-check:
    node scripts/check_profiles.mjs

# Check BABUINO's SSH worker and SFTP access.
[windows]
remote-doctor:
    @powershell.exe -NoLogo -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 doctor

# Run committed Holosphere native tests on BABUINO.
[windows]
remote-test:
    @powershell.exe -NoLogo -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 test

# Build and smoke-test the pinned WASM engine on BABUINO.
[windows]
remote-build:
    @powershell.exe -NoLogo -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 build

# Build and install a verified engine into the paired Daydream worktree.
[windows]
remote-install:
    @powershell.exe -NoLogo -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 install

# Run the paired BABUINO and local Daydream checks.
[windows]
distributed-ci:
    @powershell.exe -NoLogo -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 check

# Show the latest recorded BABUINO run for this worktree.
[windows]
remote-status:
    @powershell.exe -NoLogo -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 status
