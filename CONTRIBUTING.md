# Contributing

This repository holds the Holosphere engine and firmware; the browser simulator
lives in the sibling [daydream](https://github.com/woundedlion/daydream)
repository and is built and installed from here. Read `README.md` §2 and §9 first —
§2 describes the architecture, and the §9 file map is gated against the tracked tree.
[§8 Building and Testing](README.md#8-building-and-testing) has the commands for all three
targets: the Teensy firmware, the WASM module, and the native test suite.

## Licensing

`LICENSE` grants PolyForm Noncommercial 1.0.0 to everything outside `effects/`
except three named paths: `core/engine/effects_legacy.h` is
reserved like `effects/`; `core/math/projections.h` and
`core/vendor/FastNoiseLite.h` are MIT. All rights over `effects/` are reserved. Every
tracked C/C++ source carries the header its path is granted, and
`tools/license_check.py` gates that in CI. A new source file needs the header
before it lands; a new generated one needs its generator to emit it.

## Landing model

`master` is **fast-forward only**. `.githooks/reference-transaction` refuses any
non-fast-forward move of the ref, so a rewind needs a deliberate one-shot token
(the hook's header documents it). The workflow this enforces:

1. Branch in a worktree taken off the ref, never off a possibly-stale `HEAD`:
   `git worktree add <path> -b <branch> $(git rev-parse refs/heads/master)`.
2. Commit there. Never commit in someone else's tree, and never `cd` into a
   tree — pass `git -C <path>` so a stray working directory cannot commit in the
   wrong one.
3. Land by rebasing onto the live tip and merging fast-forward only:
   `git -C <main> merge --ff-only <branch>`. A refusal means a peer moved the ref
   or the main tree carries overlapping work; re-read the tip and rebase again.
   Never stash or discard another session's work to make a landing fit.

New commits always run the pre-commit hook. When regenerating a series by
explicitly committing content that already passed the hook, you may use
`git commit --no-verify` for those commits.
Before a series lands, its tip must pass
`bash tools/commit_checks.sh <base>..<tip>`, with `<base>` the master commit it
lands on. That runs the hook's checks once over the series' net change, plus
the whole-tree documentation, build-pin and lint checks the hook leaves out,
reading every file as of `<tip>`.

One logical change is one commit, with an imperative subject naming the
component (`scan: clamp the row index before the cast`).

Quoted first-party includes use repository-root paths, such as
`#include "core/math/3dmath.h"`. The repository root is the sole first-party
include directory; generated build headers use their build directory.
`tools/include_paths.py` also checks dependency direction: `core/` excludes
`effects/`, `targets/`, `workbench/`, `hardware/`, `tests/` and `tools/`;
`hardware/` excludes `effects/`, `targets/`, `workbench/` and `tests/`;
`effects/` excludes `targets/`, `workbench/`, `hardware/` and `tests/`;
`workbench/` excludes `effects/`, `targets/` and `tests/`. `core/pattern/` excludes
`core/color/`, `core/render/`, `core/control/` and `core/animation/`.
`FORBIDDEN_PREFIXES` in `tools/include_paths.py` also defines file-specific
layers for pattern and color modulation headers. Vendored core code and
`core/engine/effects_legacy.h` are exempt from direction checks. The first-party
`core/vendor/FastNoiseLite_config.h` follows the `core/` direction rules.
The parsed include graph also keeps the pure sampling-surface header free of
direct or indirect Canvas dependencies; Canvas simulation adapters live in
`core/render/spacetime/simulation.h`. Staged checks inspect the changed subgraph;
the whole-tree CI check validates complete dependency paths.
The profiling headers `tools/pc_sampler.h`, `tools/profile_isr_window.h` and
`tools/profile_clock.h`,
plus `tools/phantasm.ld`, follow the
`hardware/` direction rules. Linker imports use GNU ld `INCLUDE` syntax.

Test headers own their namespaces and include their dependencies at file scope.
Shared fixtures contain support declarations; case headers include only the
fixtures and sibling declarations they use. `cmake --build --preset tests --target
test_header_contracts` compiles each header independently with the host test
configuration. Native CI runs that target directly. The `excluded_targets`
build includes it for `just test` and `just remote-test`.

Use `HS_FLASH_MEMBER` for internal cold inline, template and COMDAT functions.
`HS_ITCM_MEMBER` marks a
non-inlined function kept in ITCM at the translation unit's optimization; on
host it expands to nothing, unlike `HS_NOINLINE_NOCLONE`.

Place new out-of-line shared render kernels in cached flash with
`HS_HOT_FLASH_MEMBER`. Use ITCM when a Teensy measurement shows a live-frame
timing benefit, and record the comparison with the placement change.

Before landing a refactor, search the old identifiers and behavior wording
across source comments and maintained documentation with `rg -n -i -F --
'old behavior phrase' .`. Read each match and correct stale contracts in the
same commit. Repeat the search after editing. For wording that should disappear
entirely, `python tools/docs_check.py --skip-checkout daydream --retired-term
'old behavior phrase'` rejects remaining matches in tracked text; repeat
`--retired-term` for each phrase. Review any accurate historical references
separately. The normal documentation gate still checks paths and counts.

## Comments

A comment records what a reader cannot get from the code. A cost, error bound,
threshold or count stated in a comment needs a `static_assert` or test beside it
that pins the figure; otherwise state the property without the number. Name
code by its symbol in backticks; `tools/docs_check.py` fails when a backticked
symbol or path in a C/C++ source comment no longer exists.

A test's name and brief state the one behaviour it asserts, in one line; a
file or suite header states its purpose, not an inventory of its cases. Update
both when the assertions change.

## Design specs

[The specifications index](docs/specs/README.md) lists the design contracts
that span several files. A change that moves such a contract carries the
corresponding spec update with it.

A change that stays inside one file needs no spec. A new subsystem other code
will be written against does: land the spec with the implementation, not after
it.

## Gates

Host tooling and Git hooks require Python 3.11 or newer. Set `HS_PYTHON` to
select the interpreter used by `just` and the pre-commit and post-commit hooks.
Pre-push jobs that run through `just` or scripts that honour `HS_PYTHON`
also use that interpreter. Other jobs run `python` from `PATH`. Both
interpreters need the locked tools. CI uses the version pinned in
`tools/build_pins.py`.
Install the combined host tool locks with
`python -m pip install --require-hashes -r requirements/dev.txt`;
`just setup` repeats that install, verifies Node, and installs this repository's
npm dependencies. Ninja, Emscripten and the firmware toolchain remain separate
prerequisites for their respective targets.

The engine CI gates run in `.github/workflows/ci.yml` behind the aggregate
`CI green` check. Local hooks and the sibling simulator checks below have
separate entry points. `.githooks/pre-commit` is a fast prefilter over the staged
files — format, lint, license headers, include paths and encoding; the
protected branch's `CI green` status is the authoritative correctness gate.

- **`.githooks/pre-commit`** — rejects staged whitespace errors, checks staged
  first-party C++ with clang-format, and runs ruff/eslint/shellcheck on staged
  sources with the staged lint configuration. It then runs
  `tools/license_check.py`, `tools/include_paths.py` and
  `tools/encoding_check.py` with `--staged`, over the staged content of the
  staged files only, so the verdict is on what is being committed rather than
  on the working tree. A required tool missing for an applicable change fails
  the commit rather than skipping the check. Configuring the `tests` preset
  points `core.hooksPath` at `.githooks` for you. Setting `core.hooksPath` also
  enables the post-commit size-trail capture, which can run Python and append
  to `teensy-size-trail.tsv` in the Git common directory.
- **`bash tools/commit_checks.sh <base>..<tip>`** — the hook's checks over a
  commit range's net change, plus the whole-tree checks the hook leaves out:
  `tools/docs_check.py` (without `--sync`), `tools/docs_images.py`,
  `tools/build_pins.py --check`, the whole-tree license, include and encoding
  checks, the whole-tree lint gate when `.clang-format`, `ruff.toml` or
  `eslint.config.mjs` changes, and, when the profile archive, its validator or
  its effect roster inputs change, the archive structure and coverage gate
  using the pinned Node version. Every file is read as of `<tip>`. It also
  fails when the range adds an `HS_CHECK` site (including a copy), unless a
  case registered in `tests/death/registry.h` pins it or a `// no death case: <reason>`
  comment on its line or the line above waives it (a host-unreachable guard).
- **`.githooks/pre-push`** — checks new guards in each pushed range the same
  way, then runs `tools/local_ci.sh --commit` on each pushed ref's tip
  commit. The wasm32 operator catalog check runs first and builds only its
  exporter with Emscripten. The default checks include lint, provenance and
  undocumented-member coverage with pinned Doxygen. Matching source changes
  trigger a focused native build and tests, a run of the `scan`, `plot_scan`,
  `sdf` and `filter` modules at the physical display profile, or a Phantasm
  firmware size check.
  Regenerate a stale catalog with
  `cmake --build --preset wasm-release --target regenerate_engine_catalog`.
  GitHub runs the full optimized, WASM, firmware and API documentation jobs.
  Run the full Windows suite, the WASM startup stack and payload checks
  (`wasm-smoke`), or another available job with
  `bash tools/local_ci.sh --commit <sha> -- <job>...`. Off Linux,
  `optimized-tests` covers only `ieee` and `ndebug-death`. The focused Clang 22
  fast-math suite is also available as `fastmath-smoke` on Linux.
  By default, each of the PCB and Python suites runs when one of its inputs
  has changed since the merge base with `origin/master` or the diff fails.
  The PCB job runs before the concurrent lanes to isolate KiCad from native
  compilation. The native and Python jobs run alongside the remaining checks.
  `CMAKE_BUILD_PARALLEL_LEVEL` and `HS_PYTHON_TEST_WORKERS` cap their fan-out.
  `bash tools/local_ci.sh --plan` shows the default jobs for the current commit.
  `bash tools/local_ci.sh --list` prints each job's local runner or the reason it cannot run locally,
  and `--check` fails when a `ci.yml` job has neither.
  It runs in a dedicated worktree beside the checkout
  (`../temp/<repo>-local-ci`, or `HS_LOCAL_CI_DIR`) whose build trees persist,
  so peers' uncommitted work cannot affect the verdict; one run holds the lock
  at a time. Only full runs read and write the passed-commit record; named
  jobs always run. Missing PlatformIO libdeps environments are copied from
  the main checkout. Tools that are
  not on `PATH`, such as the pinned Doxygen and Graphviz, are added with
  `git config --add hs.localCiPath <dir>`; the sibling `../emsdk` and
  `../daydream` checkouts are found automatically.
- **Shell edits:** the pre-commit hook runs `shellcheck -x` on staged `.sh` files and `.githooks/` scripts. Install its pinned prerequisite with `pip install --require-hashes -r requirements/shellcheck.txt`.
- **clang-format is pinned to 22.1.8.** A different major reflows unrelated
  code, so the hook fails rather than trusting an off-major verdict. Install the
  pin (`pip install --require-hashes -r requirements/clang-format.txt`) or
  point `CLANG_FORMAT` at a `clang-format-22` binary reporting that exact
  version. `tools/build_pins.py --check` catches partial updates to selected
  pins, including clang-format, CMake and Python. `platformio.ini` separately
  pins the Teensy platform, ARM toolchain and Arduino framework.
- **Guard tests:** Prove that a valid companion fixture is accepted. For the
  guarded fixture, assert the intended result or diagnostic. Deleting the
  guarded line must fail the test; an unrelated rejection cannot satisfy it.
- **Behavioral tests:** For every new or strengthened test, name a concrete
  mutation of production code that must make it fail. Use an independent
  expected result and assert the observable effect before a helper can perform
  the behavior being tested. Exercise that mutation when practical, restore the
  production code, and record the mutation and observed result in the change's
  validation notes. A test that stays green needs a stronger assertion.
- **Native suite.** `just test` sets CI's `HS_SMOKE_FRAMES=120`,
  `HS_SKIPS_ARE_ERRORS=1` and `HS_BUFFER_FREE_WATCHDOG_US=30000000`.
  Set `HS_EFFECTS_FULL=1` to run the full-resolution leg locally. For a
  targeted run with the defaults, use
  `cmake --preset tests && cmake --build --preset tests`,
  `cmake --build --preset tests --target excluded_targets`, then
  `ctest --preset tests`. The 8-frame smoke default runs too briefly for a
  preset transition to arm.
- **Render no-op proof:** a refactor or performance change that should not
  move any pixel runs `bash tools/render_diff.sh <base>`, which builds `<base>`
  in a dedicated worktree and compares its render hashes with the working
  tree's build. The hashes cover sampled frames and sizes. Nothing is
  committed; the filter-pipeline effects assert properties instead of recorded
  hashes. The `render_hashes` module hashes every roster effect at every preset
  at 96×20 with the simulator's load settings, once on one frame timestamp and
  once at column times (`<Effect>/timed`). The default run includes it when
  `<base>` has it; `bash tools/render_diff.sh --report <base>` builds only that
  module (`test_render_hashes`) and lists the changed renders per effect
  (`AlienBrain p0-p3`). The non-blocking `render-hash-report` CI job runs that
  report against the push's previous tip or the pull request's base and
  writes it to the job summary.
- **Approximation captures:** the fast Peirce framebuffer oracle keeps preset 4's
  restored projection, field and palette path, with hue-modulation amounts set to
  zero before preparation. Its 256-code ceiling isolates projection error; it
  does not bound the authored preset's final hue-shifted color. The full production
  hue oracle retains its separate 3066-code ceiling. Native and WASM capture
  producers also report the authored-hue Peirce comparison as a coupled diagnostic:
  a small projection perturbation can cross the canonical gamut mapping's
  discontinuity. These diagnostics have no isolated projection pass/fail claim.
- **Node script suite.** `npm test` runs every `scripts/*.test.mjs` suite to
  verify the project's Node tooling and contracts. CI runs it as
  its own `scripts-unit-tests` job. Set `HS_BROWSER_TESTS=1` when running
  `node --test scripts/screenshot_resolution.test.mjs scripts/png_probe.test.mjs`
  to include the Chromium capture-descent and PNG-decoder parity tests; first run `npm ci` and `npx playwright install chromium`.
- **Native variants and coverage:** `sanitizers` runs the whole suite under
  ASan and UBSan. `thread-sanitizer` runs the concurrency modules under TSan,
  compiles the targets excluded from the default build and runs `scan`,
  `plot_scan`, `sdf` and `filter` at the physical display profile.
  `optimized-tests` runs the optimized flavours,
  including the death harness with `NDEBUG`. `code-coverage` enforces aggregate
  and directory coverage and runs the generated-table pins. The full Windows
  suite is the manual local CI job `windows-tests`. Pre-push runs the focused
  `windows-smoke` subset when native inputs change.
- **Generated-source provenance:** `lut-provenance`, `reaction-graph-provenance`,
  `gamut-lut-provenance`, `srgb-decode-provenance` and `patterns-provenance`
  regenerate their artifacts and compare them with committed bytes. Pre-push
  also runs `tangent-field-provenance` to check `core/math/tangent_field_constants.h`
  when its inputs change. Change the generator or authored input and regenerate
  the artifact. Hand-editing its output fails the check.
- **Firmware:** `teensy-size` enforces firmware memory and layout budgets, and
  `teensy-warnings` checks every PlatformIO environment with the pinned toolchain.
  Its cold capture also covers composed profiling knobs, PC sampling,
  plot-stall attribution and the render hash probe on `phantasm_rev12`.
  The warning gate includes source diagnostics and fileless C compiler, C++
  compiler, linker and command-line diagnostics. C++-only options stay in
  `CXXFLAGS`; shared build flags must also be valid for C sources.
  For an archived capture from another checkout, pass that checkout's
  `--platformio-ini` path so absolute diagnostics use its repository root.
  The local entry points are `just teensy-size` and `just teensy-warnings`.
- **Published artifacts:** `wasm` builds and verifies the engine bundle;
  `screenshot-gallery` checks capture membership and images. `docs-doxygen`
  builds the API reference with warnings treated as errors and runs the
  symbol-coverage gate. These complement
  the Markdown and image-reference checks below.
  Local Doxygen recipes and the coverage gate use the selected Python
  interpreter for the linker-script filter, including `HS_PYTHON` in `just`.
- **Host-Python tool suites:** `just python-test` and the CI `python-tests`
  job run `python tools/run_python_tests.py` across all tracked Python suites,
  including firmware gates, profiling tools, build checks and PCB generators.
  It rejects empty suites and propagates failures. `just python-ci` runs the
  job's shared script, which also checks routed candidate status and provenance
  with `hardware/phantasm/gen/release.py check-candidates`, then routed PCB
  metadata with `hardware/phantasm/gen/board_metadata.py --check`. CI then builds
  the native layout backend with `python tools/layout_native.py --build <library>`
  and reruns the affected suites with `HS_LAYOUT_NATIVE=<library>`.
  Install the same locks as CI first
  (`requirements/numpy.txt`, `requirements/ortools.txt`, `requirements/ruff.txt`,
  `requirements/shellcheck.txt`, `requirements/unicorn.txt` and
  `requirements/cmake.txt`). These tests require neither the ARM toolchain
  nor KiCad.
- **PCB:** `pcb-tests` runs the KiCad-backed generation, DRC, parity and
  fabrication suite (`python tools/run_python_tests.py --suite hardware/phantasm/gen/tests`)
  against pinned KiCad 10.0.4; locally it needs that KiCad install.
- **Lint:** `just lint` checks `just --fmt --check`, working-tree whitespace,
  invalid UTF-8, NUL bytes and reversible cp1252 mojibake in tracked text
  (`tools/encoding_check.py`),
  declared line endings, canonical first-party includes, Python selection and
  ruff, JavaScript selection and eslint, tracked shell files with shellcheck, the profiling roster, and
  actionlint last. CI applies the
  corresponding checks; the hook lints staged Python, JavaScript, and shell files.
- **Documentation:** the ci.yml docs-markdown job runs `tools/docs_check.py`
  without `--sync`. It checks fences, links, anchors, backticked repo paths
  with a source-file suffix and backticked symbols in C/C++ comments. It also
  checks the README's file map against the tracked tree and its effect counts
  against `HS_EFFECT_LIST`. `just docs-sync` regenerates the maps and counts first,
  then runs the same checker, so the repaired diff lands with the change.
  `python tools/docs_images.py` resolves every documented `<img>` against the
  tracked tree. It only reports; `--stage` copies the images into a built
  Doxygen tree and is the sole mode that writes.
  The pre-push `docs-coverage` job (`just docs-coverage`) and the CI
  `docs-doxygen` job run the symbol-coverage gate and require
  doc comments on the symbols it checks, an `@file` block for each input file,
  and `@param` and `@return` where applicable.
  Doxygen leaves private members and enumerators outside its undocumented-symbol
  warnings. The gate scans source for undocumented empty structs and concepts
  and uses Doxygen XML to check public user-written no-argument constructors.
  Its symbol exemptions cover defaulted or deleted members,
  assignment operators, container aliases, per-model
  `Pullback::Interp::Op` contract members, effect-spec overrides of
  `Pullback::Spec` fields, trait-specialization `Type` results, test-module
  `run_*_tests` entry points, and macros undefined by the same file or by a
  quoted header it includes. Both
  run it over `tests/` and `tools/` with `--allowlist
  tools/ci/doc_coverage_tests_allowlist.txt`: a listed file's findings pass, a
  listed file with none fails, and paths only leave the list.
- **License headers:** `python tools/license_check.py`. The staged-tree
  pre-commit check and `just license-headers` run it; `just python-test` runs
  the checker's unit tests.
- **Simulator:** in the daydream checkout, `npm ci` then `npm test`; its
  `pre-push` hook runs lint, typecheck, the import-map and Tailwind stylesheet freshness
  checks, and three workflow helper tests. The full JavaScript suite is separate. daydream's deployment gate
  tests an immutable Holosphere/daydream pair before publishing; Holosphere CI
  does not run a daydream consumer job. See daydream's deployment documentation.

Outside the replay rule in [Landing model](#landing-model), `--no-verify` is
the explicit emergency escape from the local prefilter. It does not bypass
protected-branch CI.

## On-device uploads

Use `tools/profile_one.sh` for build, upload and capture under the shared
device lock. It flashes the full shipping Phantasm image and selects the
starting effect over USB after boot. `--segment` chooses a standalone segment
and `--synchronized` uses the hardware-strapped master. Use `profile_sweep.sh
full-1` and `full-2` from separate checkouts at the same commit to cover the
playlist on two boards. Captures use complete authored slots and record the
full firmware hash. The checkout build lock is released once a cached image
is staged, or after flashing when the image is uncached.
Default log and image names add `_seg1`, `_seg2` or `_seg3` for those segments
and `_sync` for synchronized captures. Segment 0 has no extra suffix.
Concurrent captures with the same default path need distinct
`HS_PROFILE_LABEL` or `HS_PROFILE_OUT` values. For `g1_ship` through `g6_ship`,
leave `HS_PROFILE_OUT` unset and use `HS_PROFILE_LABEL` to label each effect's log.
Use `tools/parse_profile.py` to read archived logs from standalone images.

Use `tools/parse_phantasm_profile.py` to compare two sweep halves against a
previous sweep CSV. The captures must cover all current playlist rows with
matching full firmware hashes and one segment and timing role. The report ranks
new peaks from highest to lowest, omits retired effects and shows "n/a" for
previous values and deltas when an effect has no baseline.

The default uploader uses the verified headless TyTools release
when installed. Install the pinned Windows executable once with:

```sh
python tools/setup_teensy_uploader.py
```

The installer verifies the release archive and executable hashes, retains
the release license and records provenance under the user's .holosphere/tools
directory. Uploads verify the executable again; they do not download tools.
The version, official release URL and hashes are declared in
`tools/teensy_upload.py`.

Set `HS_TYCMD` to a native Windows executable path to select another copy of
the pinned tool. `HS_UPLOAD_BACKEND=headless` requires headless upload;
`HS_UPLOAD_BACKEND=vendor` explicitly selects the PlatformIO vendor uploader.
Without an installed headless tool the default remains the vendor uploader.
A selected tool's checksum, version or upload failure is reported without
silently switching uploaders.

The headless path resolves the lock's exact COM interface to one Teensy 4.0
serial number and USB location, then pins both identities through reboot and
upload. Missing or ambiguous matches fail. The claim token is checked again
before upload, tool calls have timeouts, RTC is preserved, and the selected
board and firmware hashes are printed with the tool provenance. The helper's
`--resolve` mode only verifies the tool; uploading requires the held claim.

## Reporting a vulnerability

Report privately through GitHub's security advisories for this repository
("Security" → "Report a vulnerability") rather than opening a public issue.
