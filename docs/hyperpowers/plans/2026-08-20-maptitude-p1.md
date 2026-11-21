# Maptitude Phase 1 (Foundation and Safety) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Spec:** `docs/hyperpowers/specs/2026-08-20-maptitude-p1-design.md` (binding authority)

**Goal:** Restore a working local build on OpenEye 2026.1.0, install a characterization test harness that pins current numeric behavior, then fix every memory-safety, undefined-behavior, and input-validation defect found in the audit without changing any score.

**Architecture:** Phase 1 is deliberately *neutral*: after it lands, every metric returns the same number it returns today, with four documented exceptions. The mechanism that makes that claim checkable is a pin (characterization) test suite generated from the pre-fix binary and committed *before* any fix is applied. Safety fixes then land against a suite that fails loudly on any numeric drift. Validation is added at consumer entry points as free functions rather than in constructors, because `UnitCell` has public mutable members and a default constructor that yields an invalid cell.

**Tech Stack:** C++17, CMake 3.16+ / scikit-build-core, SWIG 4 (module `_maptitude`), OpenEye Toolkits 2026.1.0 (OEChem, OEGrid, OESystem), FFTW3, nanoflann, GoogleTest v1.15.2, pytest, `vrzn` for version management.

## Global Constraints

- **OpenEye version: 2026.1.0 everywhere.** SDK tarballs, the `openeye-toolkits` Python pin, the dependency floor in **both** manifests — `pyproject.toml:26` and `python/pyproject.toml:10`, each carrying its own copy of `openeye-toolkits>=2026.1` — README Requirements, and CI. No selector may remain on 2025.2.x. The one deliberate exception is the synthetic `'2025.2.1'` fixture string at `tests/python/test_package_imports.py:107`, which is test data for the version-mismatch path, not a selector.
- **Every ad-hoc CMake configure carries the OpenEye root explicitly.** `CMakeLists.txt:58` calls `find_package(OpenEye REQUIRED)` unconditionally — there is no build configuration that can skip it. A bare `cmake -S . -B <dir>` reads no preset, so the `CMakeUserPresets.json` written in Task 1 does not apply to it. Every such command in this plan therefore passes `-DOPENEYE_ROOT="${OPENEYE_ROOT}"` from the export Task 1 Step 5 establishes, and, because none of them needs the SWIG bindings, `-DMAPTITUDE_BUILD_PYTHON=OFF` — which also removes the `find_package(Python3 ... REQUIRED)` at `CMakeLists.txt:49-50` and with it any risk of silently selecting a system interpreter instead of `.venv/bin/python`. An unset `OPENEYE_ROOT` makes the flag empty and configure fails loudly at the `find_package`, which is the intended behavior. Preset-driven builds (`cmake --preset local-debug`, `cmake --build build-debug`) are unaffected and keep the Python bindings on.
- **Neutrality invariant.** No metric value may change, except the four documented exceptions in spec Section 1.2: (1) non-orthorhombic cell rejection, (2) `wrap_and_pad_grid` nullptr disambiguation, (3) the `coverage` sigma sentinel, (4) `OEGridSameGeometry` strictness.
- **Compatibility budget: free rein, pre-1.0.** Breaking changes are permitted. No shims, no deprecation layers, no dual code paths. Record breaks in `CHANGELOG.md`.
- **Leverage the OpenEye toolkits.** Prefer an existing OE API over hand-rolled code (`OEGridSameGeometry`, `OESystem::OEReadGrid`, `OEAssignBondiVdWRadii`).
- **C++ naming.** Classes and methods `PascalCase`; public free functions `lower_snake_case`; constants and enums `CAPITAL_SNAKE_CASE`; variables `lower_snake_case`. File-local static helpers in this codebase are `PascalCase` (`GenerateMillerIndices`, `ParseComponent`, `PrepareStructure`) with pre-existing snake_case exceptions (`compute_map_stats`) — match the file you are editing; do not rename existing symbols.
- **Comments** justify themselves: explain why, not what. Doxygen/RST-compatible for C++, reStructuredText (`:param:`, `:returns:`, `:raises:`) for Python.
- **No emojis** anywhere. No attribution lines, no `Co-Authored-By`, no text implying AI assistance in code, comments, or commit messages.
- **Do not commit** `docs/hyperpowers/**` (spec and plan files). They are gitignored working files.
- **Default branch is `master`.** Do not push unless explicitly asked.
- **Version bumps use `vrzn`** (`/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn`). Never hand-edit a version string that `vrzn.toml` manages.
- **Preserve unrelated working-tree changes.** Six files are already modified before this work begins: `.gitignore`, `CMakeLists.txt`, `benchmarks/helpers.py`, `pyproject.toml`, `tests/python/conftest.py`, `tests/python/test_validation.py`. Stage only the files each task names, and for these six, **stage hunks, not files**. Run `git status --short` at the start of Task 1 and record the list; it is the authoritative set. Whenever a commit step in this plan names one of them, use `git add -p <file>` and accept only the hunks you wrote, then verify before committing:

  ```bash
  git diff --cached --stat
  git diff --cached <file>
  ```

  Every staged hunk must be one you authored for the current task. If a pre-existing edit slipped in, `git restore --staged <file>` and redo the hunk selection. Never `git checkout`, `git restore` (without `--staged`), `git stash`, or `git clean` — those discard the user's work rather than unstaging it.
- **Line numbers are navigation, not addresses.** Every `file:line` reference in this plan was taken at commit `5848b0d` and will have drifted by the time you read it, because earlier tasks in this same plan edit the same files. `swig/maptitude.i` is edited by Tasks 7, 12, 13, 14, and 16; `src/DensityCalculator.cpp` by Tasks 8, 9, and 15; `tests/cpp/CMakeLists.txt` by Tasks 2, 3, 4, 5, 6, and 8. Locate the code by its content — grep for the surrounding text quoted in the task — and use the cited line only to know roughly where to look. A line number that no longer matches is expected and is not a reason to stop; a *quoted snippet* that no longer exists anywhere in the file is a real problem and should be reported.
- **Sequencing is load-bearing** (spec Section 6): build → pins → fixes → pin reconciliation → CI → docs/release. Pins written after the fixes prove nothing.

---

## File Structure

**New files**

| File | Responsibility |
| --- | --- |
| `tests/cpp/fixtures.h` | Shared deterministic builders for molecules and grids. Header-only, `static inline`. |
| `tests/cpp/test_metric_analytic.cpp` | Tier 1: analytic property assertions that hold independently of the implementation. |
| `tests/cpp/generate_pins.cpp` | Standalone executable that prints a complete `pin_values.h` to stdout. Not part of `maptitude_tests`. |
| `tests/cpp/pin_values.h` | Generated, committed. Golden values at 17 significant digits. |
| `tests/cpp/test_metric_characterization.cpp` | Tier 2: pins the five metrics against `pin_values.h`. |
| `tests/cpp/test_density_calculator_characterization.cpp` | Tier 2: pins `DensityCalculator::Calculate`, the only 600-line file with zero C++ tests. |
| `tests/cpp/test_input_validation.cpp` | Rejection tests for every new throw site. Named to avoid confusion with `tests/python/test_validation.py`. |
| `tests/cpp/test_grid_io.cpp` | Tier 3: reads a real CCP4 map with `OESystem::OEReadGrid` and scores against it. |
| `tests/data/make_test_map.py` | Regenerates the committed CCP4 fixture deterministically. |
| `tests/data/test_map.ccp4` | Small committed real-format map. |
| `tests/python/test_exceptions.py` | Asserts the five exception classes import and are correctly parented. |
| `.github/workflows/cpp-tests.yml` | Push/PR-triggered C++ build + `ctest`. `build-wheels.yml` only fires on `v*` tags. |
| `CHANGELOG.md` | Records the capability regression and the exception-type break. |

**Modified files**

| File | Change |
| --- | --- |
| `CMakePresets.json` | Remove machine-specific absolute paths. |
| `tests/cpp/CMakeLists.txt` | Register new test sources and the pin generator. |
| `include/maptitude/Error.h` | Add `CellError`. |
| `include/maptitude/UnitCell.h` / `src/UnitCell.cpp` | Add and call `validate_cell`. |
| `include/maptitude/QScoreOptions.h` | Setter validation. |
| `src/DensityCalculator.cpp` | Orthorhombic guard; FFTW RAII. |
| `src/SymOp.cpp` | `isdigit` UB fix; rotation-coefficient restriction. |
| `src/GridOps.cpp` | `OEGridSameGeometry`; empty-atom-set throw. |
| `swig/maptitude.i` | Exception bindings; mask typemap checker; grid wrapper copy; wrapper hygiene. |
| `python/maptitude/__init__.py` | Re-export the five exception classes. |
| `tests/python/test_maptitude.py` | Remove the duplicate `_has_openeye`. |
| `.github/workflows/build-wheels.yml` | 2026.1.0 selectors; version assertion. |
| `pyproject.toml` | Dependency floor. |
| `README.md` | Exception taxonomy; narrowed cell domain; Requirements bump. |
| `vrzn.toml` | Manage `__version__` in `swig/maptitude.i`. |

**Risk tier summary:** 6 high (Tasks 4, 5, 7, 13, 14, 15), 14 standard, 0 low.

Tasks 4 and 5 are high because the rubric's high tier covers "any script whose
output other machinery trusts" and "durable-record writers." `generate_pins.cpp`
writes `tests/cpp/pin_values.h`, a committed durable record that Tasks 8-16 are
measured against and that Task 17 audits. Every neutrality claim in Phase 1
rests on those numbers being correct at the moment they were captured; nothing
downstream can detect a pin that was wrong from birth.

---

## Phase A — Restore the build (spec Section 2.1, sequencing step 1)

### Task 1: Make the build reproducible on OpenEye 2026.1.0

**Risk tier:** standard — build configuration touching a committed developer-facing file; no library code changes, but everything downstream depends on it.

**Files:**
- Modify: `CMakePresets.json`
- Modify: `.gitignore`
- Test: manual — a clean configure, build, and full existing test run

**Interfaces:**
- Consumes: nothing.
- Produces: a working `build-debug/` tree and the invocation every later task uses to run C++ tests:
  `cmake --preset debug && cmake --build build-debug -j && ctest --test-dir build-debug --output-on-failure`

**Background.** `CMakePresets.json` currently hardcodes two paths that no longer exist on any machine:

```json
"OPENEYE_ROOT": "/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal",
"Python3_EXECUTABLE": "/Users/johnss51/Applications/miniforge3/envs/main/bin/python"
```

The 2025.2.1 tree is gone (only `2025.2.3` remains under that parent) and `miniforge3` was replaced by micromamba. Deleting the stale cache alone would not fix a fresh configure — the preset would re-seed the same dead values. The fix is to remove absolute paths from the committed preset entirely and let `OPENEYE_ROOT` come from the environment (CI already supplies it) or from a gitignored `CMakeUserPresets.json`.

The 2026.1.0 install on this machine is at a **different parent directory** from the 2025.2.x tree:
`/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal`
Note `macOS-14`, not `macOS-14.8` — platform suffixes are not stable across OpenEye releases. Task 19 depends on this fact.

- [ ] **Step 1: Inspect the current preset and confirm the dead paths**

```bash
cat CMakePresets.json
ls /Users/johnss51/Support/openeye/lib/openeye/toolkits/
ls /Users/johnss51/Support/openeye/openeye/toolkits/
```

Expected: the `lib/...` listing shows only `2025.2.3` (no `2025.2.1`); the second listing shows `2026.1.0`.

- [ ] **Step 2: Remove the machine-specific cache variables from the committed preset**

Delete the `OPENEYE_ROOT` and `Python3_EXECUTABLE` entries from the hidden `default` preset's `cacheVariables`. Keep everything else (the `debug`/`release` configure presets, their `binaryDir` values `build-debug` and `build-release`, and the matching build presets) exactly as-is. Add a `description` recording how to supply the root:

```json
{
  "name": "default",
  "hidden": true,
  "description": "Common settings. Set OPENEYE_ROOT in the environment, or override it in a local CMakeUserPresets.json.",
  "generator": "Ninja",
  "cacheVariables": {
    "CMAKE_EXPORT_COMPILE_COMMANDS": "ON",
    "MAPTITUDE_BUILD_TESTS": "ON"
  }
}
```

Preserve any cache variables already present beyond those two — copy them through unchanged rather than retyping the block from scratch.

- [ ] **Step 3: Confirm the local override file is already gitignored**

```bash
git check-ignore -v CMakeUserPresets.json
```

Expected: `.gitignore:126:CMakeUserPresets.json	CMakeUserPresets.json`. It is
already there, in the **committed** `.gitignore`, so **do not append it** — a
second entry is a redundant line in a diff that should contain none.

If and only if this prints nothing, append:

```gitignore
# Developer-local CMake preset overrides (machine-specific paths)
CMakeUserPresets.json
```

and add `.gitignore` to Step 9's staging.

- [ ] **Step 4: Create the project-local Python environment**

This comes **before** the CMake configure, not after. `CMakeLists.txt:15-16`
defaults `MAPTITUDE_BUILD_PYTHON` to `ON`, and `CMakeLists.txt:49-50` then runs
`find_package(Python3 COMPONENTS Interpreter Development REQUIRED)`. The preset
you write in Step 5 points `Python3_EXECUTABLE` at `.venv/bin/python`; if that
interpreter does not exist yet, configure fails outright.

Every Python command in this plan runs against this `.venv`. Never install into
the global micromamba `main` environment — an unpinned install there has
previously caused surprise downgrades across unrelated projects. Create it once,
here, and reuse it for all nineteen remaining tasks:

```bash
uv venv --python 3.11 .venv
uv pip install --python .venv/bin/python scikit-build-core ninja cmake swig pytest pyyaml
```

The OpenEye Python bindings must be present in this environment or the whole
Python tier of this plan skips. Install them from OpenEye's index:

```bash
uv pip install --python .venv/bin/python openeye-toolkits==2026.1.0 \
  --extra-index-url https://pypi.anaconda.org/openeye/simple
.venv/bin/python -c "from openeye import oechem; print(oechem.OEToolkitsGetRelease())"
```

Expected: `2026.1.0`. If the install fails because the index is unreachable,
say so and continue — the C++ tier (Tasks 2-6, 8-12, 15) does not need it, but
record which Python tasks were skipped rather than reporting them as passing.
Configure will still succeed: `find_package(Python3 ...)` needs the interpreter
and its development headers, not the OpenEye wheel.

Confirm `.venv` is already ignored:

```bash
git check-ignore -v .venv/
```

Expected: `.gitignore:281:.venv	.venv/`. Like `CMakeUserPresets.json`, it is
already in the committed `.gitignore` — **do not append it.** Append only if
this prints nothing.

- [ ] **Step 5: Create the local override (not committed)**

**A hidden preset named `local` would do nothing.** In the committed
`CMakePresets.json`, `debug` and `release` inherit `default` — not `local`. A
new preset that nothing inherits from is never evaluated, so
`cmake --preset debug` would still configure without `OPENEYE_ROOT`. The
override must be the preset you actually invoke. Define two visible presets
that inherit the committed ones:

```bash
cat > CMakeUserPresets.json <<'EOF'
{
  "version": 6,
  "configurePresets": [
    {
      "name": "local-debug",
      "displayName": "Debug (local OpenEye)",
      "inherits": "debug",
      "cacheVariables": {
        "OPENEYE_ROOT": "/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal",
        "Python3_EXECUTABLE": "/Users/johnss51/Development/cpp/maptitude/.venv/bin/python"
      }
    },
    {
      "name": "local-release",
      "displayName": "Release (local OpenEye)",
      "inherits": "release",
      "cacheVariables": {
        "OPENEYE_ROOT": "/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal",
        "Python3_EXECUTABLE": "/Users/johnss51/Development/cpp/maptitude/.venv/bin/python"
      }
    }
  ]
}
EOF
```

`binaryDir` is inherited, so `local-debug` still writes to `build-debug` and
every later `cmake --build build-debug` in this plan works unchanged. Only the
configure command changes.

**Export the root as well, in every shell you work in.** This is not an
either/or with the preset file. `CMakeUserPresets.json` only applies to commands
that go through `cmake --preset`; five later tasks configure throwaway build
directories with a bare `cmake -S . -B <dir>`, which never reads a preset. Those
need the root in the environment:

```bash
export OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal
```

The environment variable is a genuine equivalent for the preset route too, not a
fallback: the `FindOpenEye.cmake` module fetched by `CMakeLists.txt:39-46` tests
`DEFINED ENV{OPENEYE_ROOT}` and searches `$ENV{OPENEYE_ROOT}/include` and
`$ENV{OPENEYE_ROOT}/lib`. So if you would rather not write a local preset file
at all, `cmake --preset debug` with the export above works — but note that route
does **not** pin `Python3_EXECUTABLE`, so `find_package(Python3 ...)` will take
whatever interpreter is first on `PATH` rather than `.venv/bin/python`. Prefer
the preset file for the preset-driven builds; keep the export regardless.

Confirm the export survives into the shell you will actually run builds from:

```bash
test -d "${OPENEYE_ROOT}/include" && test -d "${OPENEYE_ROOT}/lib" && echo "OPENEYE_ROOT ok"
```

Expected: `OPENEYE_ROOT ok`. If it prints nothing, the variable is unset or
points at a tree that no longer exists, and every bare-configure step later in
this plan will fail at `find_package(OpenEye REQUIRED)`.

- [ ] **Step 6: Remove the stale cache and configure fresh**

```bash
rm -rf build build-debug
cmake --preset local-debug
```

Expected: configure succeeds and reports the 2026.1.0 OpenEye root.

If you took the environment-variable route instead, run `cmake --preset debug`
with `OPENEYE_ROOT` exported. Either way, verify the root actually resolved
rather than trusting a silent success:

```bash
grep -i "openeye" build-debug/CMakeCache.txt | head
```

Expected: the cached OpenEye include and library paths all sit under the
2026.1.0 tree. If any still point at 2025.2.1, the override did not take —
re-check which preset name you configured.

- [ ] **Step 7: Build and run the existing suite**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: the eight existing C++ test files (`test_unit_cell`, `test_symop`, `test_residue`, `test_scattering_factors`, `test_density_score_result`, `test_grid_ops`, `test_spatial_index`, `test_scoring_helpers`) all pass. Record the pass count — later tasks compare against it.

- [ ] **Step 8: Confirm the Python suite still builds and passes**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -m pytest tests/python/ -v
```

Expected: passes, or skips cleanly where OpenEye Python bindings are unavailable. `tests/python/test_validation.py` has uncommitted local edits and depends on `assets/mapq`; a skip there is acceptable and expected. Do not modify it.

- [ ] **Step 9: Commit**

**This task normally stages one file.** Steps 3 and 4 both confirmed their
entries are already in the committed `.gitignore`, so there is nothing of yours
to add to it. `.gitignore` is one of the six pre-dirty files and its whole diff
belongs to the user — leave it alone.

```bash
git add CMakePresets.json
git status --short
```

Expected: `M  CMakePresets.json` staged, and the six pre-dirty files still
showing as unstaged ` M`. If `.gitignore` appears as staged, you appended
something you should not have: `git restore --staged .gitignore`, then remove
your appended lines with an editor — do **not** `git checkout` the file, which
would destroy the user's uncommitted work.

Only if Step 3 or Step 4 genuinely found its entry missing and you appended it,
stage that one hunk as well:

```bash
git add -p .gitignore
git diff --cached .gitignore
```

Expected in that case: only the line you added.

```bash
git commit -m "build: remove machine-specific paths from CMake presets"
```

---

## Phase B — Build the test harness (spec Section 3, sequencing step 2)

Everything in Phase B must land **before** any fix in Phase C or D. A pin generated after a fix pins the fixed behavior and proves nothing about neutrality.

### Task 2: Deterministic test fixtures

**Risk tier:** standard — new shared header consumed by five later test files; a wrong builder silently corrupts every downstream pin.

**Files:**
- Create: `tests/cpp/fixtures.h`
- Modify: `tests/cpp/CMakeLists.txt`
- Test: `tests/cpp/test_fixtures.cpp` (create — self-tests for the builders)

**Interfaces:**
- Consumes: nothing.
- Produces (all in `namespace MaptitudeTest`, all `static inline`, all returning by value):
  - `OEChem::OEGraphMol MakeAtomMol(unsigned int atomic_num, double x, double y, double z)`
  - `OESystem::OEScalarGrid MakeEmptyGrid(double half_width, double spacing)` — all values zero; the base the other grid builders fill in
  - `OESystem::OEScalarGrid MakeGaussianGrid(double cx, double cy, double cz, double sigma, double half_width, double spacing)`
  - `OESystem::OEScalarGrid MakeUniformGrid(float value, double half_width, double spacing)`
  - `OESystem::OEScalarGrid MakeRampGrid(double half_width, double spacing)`
  - `std::pair<OESystem::OEScalarGrid, OESystem::OEScalarGrid> MakeNegatedPair(const OESystem::OEScalarGrid& grid)`

**Why return by value, never a cached static.** `Maptitude::PrepareStructure` (`src/Metric.cpp:88-93`) mutates the molecule it is given — it calls `OEAssignBondiVdWRadii(mol)` unless a heavy atom already has a positive radius. Every metric entry point takes `OEChem::OEMolBase&` by non-const reference. A shared fixture would make test results order-dependent. Each call must produce a fresh object.

- [ ] **Step 1: Write the fixture header**

Create `tests/cpp/fixtures.h`:

```cpp
#ifndef MAPTITUDE_TEST_FIXTURES_H
#define MAPTITUDE_TEST_FIXTURES_H

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

#include <oechem.h>
#include <oegrid.h>
#include <oesystem.h>

/// Deterministic builders for metric and grid tests.
///
/// Every builder returns a fresh object by value. Metric entry points take a
/// non-const molecule reference and PrepareStructure assigns radii in place, so
/// a shared fixture would make results depend on test execution order.
namespace MaptitudeTest {

/// Build a single-atom molecule with one residue, positioned at (x, y, z).
static inline OEChem::OEGraphMol MakeAtomMol(unsigned int atomic_num, double x, double y, double z) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* atom = mol.NewAtom(atomic_num);
    const double coords[3] = {x, y, z};
    mol.SetCoords(atom, coords);

    OEChem::OEResidue residue;
    residue.SetName("LIG");
    residue.SetResidueNumber(1);
    residue.SetChainID('A');
    residue.SetBFactor(0.0);
    OEChem::OEAtomSetResidue(atom, residue);

    return mol;
}

/// Build a cubic grid spanning [-half_width, +half_width] on each axis.
static inline OESystem::OEScalarGrid MakeEmptyGrid(double half_width, double spacing) {
    double minmax[6] = {-half_width, -half_width, -half_width, half_width, half_width, half_width};
    return OESystem::OEScalarGrid(minmax, spacing);
}

/// Build a grid holding an isotropic Gaussian centred at (cx, cy, cz), peak 1.0.
static inline OESystem::OEScalarGrid MakeGaussianGrid(double cx, double cy, double cz, double sigma,
                                                      double half_width, double spacing) {
    OESystem::OEScalarGrid grid = MakeEmptyGrid(half_width, spacing);
    const double two_sigma_sq = 2.0 * sigma * sigma;
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        float gx, gy, gz;
        grid.ElementToSpatialCoord(i, gx, gy, gz);
        const double dx = gx - cx, dy = gy - cy, dz = gz - cz;
        grid[i] = static_cast<float>(std::exp(-(dx * dx + dy * dy + dz * dz) / two_sigma_sq));
    }
    return grid;
}

/// Build a grid where every element holds the same value.
static inline OESystem::OEScalarGrid MakeUniformGrid(float value, double half_width, double spacing) {
    OESystem::OEScalarGrid grid = MakeEmptyGrid(half_width, spacing);
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        grid[i] = value;
    }
    return grid;
}

/// Build a grid whose value increases linearly along x, y, and z with distinct
/// weights, so no two elements collide and no symmetry can mask an index bug.
static inline OESystem::OEScalarGrid MakeRampGrid(double half_width, double spacing) {
    OESystem::OEScalarGrid grid = MakeEmptyGrid(half_width, spacing);
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        float gx, gy, gz;
        grid.ElementToSpatialCoord(i, gx, gy, gz);
        grid[i] = gx + 10.0f * gy + 100.0f * gz;
    }
    return grid;
}

/// Return (grid, -grid). Used to assert that RSCC of exact anticorrelation is -1.
static inline std::pair<OESystem::OEScalarGrid, OESystem::OEScalarGrid>
MakeNegatedPair(const OESystem::OEScalarGrid& grid) {
    OESystem::OEScalarGrid negated(grid);
    for (unsigned int i = 0; i < negated.GetSize(); ++i) {
        negated[i] = -negated[i];
    }
    return {OESystem::OEScalarGrid(grid), negated};
}

}  // namespace MaptitudeTest

#endif  // MAPTITUDE_TEST_FIXTURES_H
```

**Why a raw array and not `OEDoubleArray`.** There is no
`OESystem::OEDoubleArray` in the C++ headers — `OEDoubleArray` is a
Python-binding type. The C++ coordinate setters are raw-pointer overloads
(`graphmol.h:96-101` declares `SetCoords(const OEAtomBase*, const double*)`
alongside `float`, `long double`, and `OEHalfFloat` variants), so a plain
`const double[3]` binds directly with no conversion.

- [ ] **Step 2: Write the fixture self-test**

Create `tests/cpp/test_fixtures.cpp`:

```cpp
#include <algorithm>
#include <set>

#include <gtest/gtest.h>

#include "fixtures.h"

using namespace MaptitudeTest;

TEST(FixturesTest, AtomMolIsFreshEachCall) {
    OEChem::OEGraphMol first = MakeAtomMol(6, 0.0, 0.0, 0.0);
    OEChem::OEGraphMol second = MakeAtomMol(6, 0.0, 0.0, 0.0);
    OEChem::OEAtomBase* atom = first.GetAtom(OEChem::OEHasAtomicNum(6));
    ASSERT_NE(atom, nullptr);
    atom->SetRadius(9.0);

    OEChem::OEAtomBase* other = second.GetAtom(OEChem::OEHasAtomicNum(6));
    ASSERT_NE(other, nullptr);
    EXPECT_NE(other->GetRadius(), 9.0);
}

TEST(FixturesTest, GaussianPeaksAtCentre) {
    OESystem::OEScalarGrid grid = MakeGaussianGrid(0.0, 0.0, 0.0, 0.6, 4.0, 0.5);
    float peak = 0.0f;
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        peak = std::max(peak, grid[i]);
    }
    EXPECT_NEAR(peak, 1.0f, 1e-6);
}

TEST(FixturesTest, UniformGridHasZeroSpread) {
    OESystem::OEScalarGrid grid = MakeUniformGrid(2.5f, 4.0, 0.5);
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        EXPECT_FLOAT_EQ(grid[i], 2.5f);
    }
}

TEST(FixturesTest, RampGridHasNoDuplicateValues) {
    OESystem::OEScalarGrid grid = MakeRampGrid(2.0, 1.0);
    std::set<float> seen;
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        EXPECT_TRUE(seen.insert(grid[i]).second) << "duplicate value at element " << i;
    }
}

TEST(FixturesTest, NegatedPairIsExactlyOpposite) {
    auto pair = MakeNegatedPair(MakeRampGrid(2.0, 1.0));
    ASSERT_EQ(pair.first.GetSize(), pair.second.GetSize());
    for (unsigned int i = 0; i < pair.first.GetSize(); ++i) {
        EXPECT_FLOAT_EQ(pair.first[i], -pair.second[i]);
    }
}
```

`<set>` and `<algorithm>` are already included above for `std::set` and
`std::max`; do not rely on transitive includes from `gtest.h` or the OpenEye
headers.

- [ ] **Step 3: Register the new test file**

In `tests/cpp/CMakeLists.txt`, add `test_fixtures.cpp` to the `add_executable(maptitude_tests ...)` source list, and make the test target see the header directory:

```cmake
target_include_directories(maptitude_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
```

Place the `target_include_directories` call after `target_link_libraries`. Keep the existing eight sources in place.

- [ ] **Step 4: Build and run**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R FixturesTest --output-on-failure
```

Expected: five tests pass. If `MakeAtomMol` fails to compile, fix the `SetCoords` / `OEAtomSetResidue` calls against the toolkit headers before proceeding — every later task depends on this header.

- [ ] **Step 5: Commit**

```bash
git add tests/cpp/fixtures.h tests/cpp/test_fixtures.cpp tests/cpp/CMakeLists.txt
git commit -m "test: add deterministic molecule and grid fixtures"
```

---

### Task 3: Tier 1 analytic property tests

**Risk tier:** standard — new test file exercising five public metric entry points; assertions must be true of any correct implementation, not of this one.

**Files:**
- Create: `tests/cpp/test_metric_analytic.cpp`
- Modify: `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: every builder from `tests/cpp/fixtures.h` (Task 2).
- Produces: nothing consumed by later tasks. These tests must keep passing through every fix in Phases C and D.

**What makes a Tier 1 assertion.** It must follow from the *definition* of the metric, so it stays true if the implementation is rewritten. A pin ("RSCC of this input is 0.8734…") is Tier 2 and belongs in Task 4. Tier 1 properties per spec Section 3.1:

| Metric | Property |
| --- | --- |
| RSCC | 1 against itself; exactly −1 against its negation; invariant under `a*rho + b` for `a > 0` |
| RSR | 0 for identical maps; symmetric in its two maps |
| Coverage | 0 or 1 on a uniform map; monotonic non-increasing in sigma |
| Q-score | ≈1 when the map is the reference Gaussian at `QScoreOptions::GetSigma()` |
| EDIAm | monotonic non-decreasing in a uniform map's level; stays within bounds |

Q-score and EDIAm properties are deliberately weaker: neither has a clean closed-form invariant that survives the map normalization and radial sampling.

**Two facts that shape the assertions.**

1. **`coverage` on a uniform grid returns 1.0, not 0.** `src/Metric.cpp:681` computes `threshold = stats.mean + sigma * stats.stddev`. On an exactly uniform float grid `stddev` is exactly 0, so the threshold equals the mean, and `src/Metric.cpp:708` scores `(rho >= threshold) ? 1.0 : 0.0` — a hit for every sigma. Assert 1.0 and say why in a comment, so a future reader does not "fix" it.
2. **Trilinear interpolation is not exact off-node.** Place atoms on exact grid nodes. With `half_width = 4.0` and `spacing = 0.5` the grid is 17 nodes per axis and the origin is node index 8 — an exact node. For Q-score, assert `EXPECT_GT(overall, 0.99)` rather than an exact 1.0.

- [ ] **Step 1: Write the analytic property tests**

Create `tests/cpp/test_metric_analytic.cpp`:

```cpp
#include <gtest/gtest.h>

#include "maptitude/CoverageOptions.h"
#include "maptitude/Metric.h"
#include "maptitude/QScoreOptions.h"
#include "maptitude/RsccOptions.h"
#include "maptitude/RsrOptions.h"

#include "fixtures.h"

using namespace Maptitude;
using namespace MaptitudeTest;

namespace {
constexpr double HALF_WIDTH = 4.0;
constexpr double SPACING = 0.5;
constexpr double RESOLUTION = 2.0;
}  // namespace

TEST(MetricAnalyticTest, RsccOfMapWithItselfIsOne) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    OESystem::OEScalarGrid grid = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING);
    DensityScoreResult result = rscc(mol, grid, RESOLUTION, nullptr, &grid);
    EXPECT_NEAR(result.overall, 1.0, 1e-9);
}

TEST(MetricAnalyticTest, RsccOfExactNegationIsMinusOne) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    auto pair = MakeNegatedPair(MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING));
    DensityScoreResult result = rscc(mol, pair.first, RESOLUTION, nullptr, &pair.second);
    EXPECT_NEAR(result.overall, -1.0, 1e-9);
}

TEST(MetricAnalyticTest, RsccIsInvariantUnderPositiveAffineRescaling) {
    OESystem::OEScalarGrid grid = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING);
    OESystem::OEScalarGrid calc = MakeGaussianGrid(0.3, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING);

    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const double baseline = rscc(mol, grid, RESOLUTION, nullptr, &calc).overall;

    // rho -> 3*rho + 7 must not move a correlation coefficient.
    OESystem::OEScalarGrid rescaled(grid);
    for (unsigned int i = 0; i < rescaled.GetSize(); ++i) {
        rescaled[i] = 3.0f * rescaled[i] + 7.0f;
    }
    OEChem::OEGraphMol mol2 = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const double rescaled_score = rscc(mol2, rescaled, RESOLUTION, nullptr, &calc).overall;

    EXPECT_NEAR(rescaled_score, baseline, 1e-9);
}

TEST(MetricAnalyticTest, RsrOfIdenticalMapsIsZero) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    OESystem::OEScalarGrid grid = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING);
    DensityScoreResult result = rsr(mol, grid, RESOLUTION, nullptr, &grid);
    EXPECT_NEAR(result.overall, 0.0, 1e-9);
}

TEST(MetricAnalyticTest, RsrIsSymmetricInItsTwoMaps) {
    OESystem::OEScalarGrid a = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING);
    OESystem::OEScalarGrid b = MakeGaussianGrid(0.5, 0.0, 0.0, 1.2, HALF_WIDTH, SPACING);

    OEChem::OEGraphMol mol_ab = MakeAtomMol(6, 0.0, 0.0, 0.0);
    OEChem::OEGraphMol mol_ba = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const double forward = rsr(mol_ab, a, RESOLUTION, nullptr, &b).overall;
    const double reverse = rsr(mol_ba, b, RESOLUTION, nullptr, &a).overall;

    EXPECT_NEAR(forward, reverse, 1e-9);
}

TEST(MetricAnalyticTest, CoverageOnUniformMapIsOne) {
    // A uniform map has stddev == 0, so threshold == mean for every sigma, and
    // the scoring comparison is >=. Every sampled point is a hit. This is a
    // property of the definition, not a bug: do not "fix" it to 0.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    OESystem::OEScalarGrid grid = MakeUniformGrid(1.0f, HALF_WIDTH, SPACING);
    DensityScoreResult result = coverage(mol, grid);
    EXPECT_NEAR(result.overall, 1.0, 1e-12);
}

TEST(MetricAnalyticTest, CoverageIsMonotonicNonIncreasingInSigma) {
    OESystem::OEScalarGrid grid = MakeGaussianGrid(0.0, 0.0, 0.0, 1.5, HALF_WIDTH, SPACING);

    double previous = 1.0;
    for (double sigma : {0.0, 0.5, 1.0, 2.0, 3.0}) {
        CoverageOptions options;
        options.SetSigma(sigma);
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        const double score = coverage(mol, grid, nullptr, options).overall;
        EXPECT_LE(score, previous + 1e-12) << "coverage rose when sigma rose to " << sigma;
        previous = score;
    }
}

TEST(MetricAnalyticTest, QScoreIsNearOneForTheReferenceGaussian) {
    QScoreOptions options;
    OESystem::OEScalarGrid grid =
        MakeGaussianGrid(0.0, 0.0, 0.0, options.GetSigma(), HALF_WIDTH, SPACING);
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);

    // Trilinear interpolation off the reference-Gaussian nodes keeps this shy of
    // an exact 1.0; the correlation is invariant under the map normalization.
    DensityScoreResult result = qscore(mol, grid, RESOLUTION, nullptr, options);
    EXPECT_GT(result.overall, 0.99);
    EXPECT_LE(result.overall, 1.0 + 1e-9);
}

TEST(MetricAnalyticTest, EdiamIsMonotonicNonDecreasingInUniformLevel) {
    double previous = -1e30;
    for (float level : {0.1f, 0.5f, 1.0f, 2.0f}) {
        OESystem::OEScalarGrid grid = MakeUniformGrid(level, HALF_WIDTH, SPACING);
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        const double score = ediam(mol, grid, RESOLUTION).overall;
        EXPECT_GE(score, previous - 1e-12) << "EDIAm fell when the level rose to " << level;
        EXPECT_GE(score, -1.0);
        EXPECT_LE(score, 1.0);
        previous = score;
    }
}
```

- [ ] **Step 2: Register and run**

Add `test_metric_analytic.cpp` to the `add_executable(maptitude_tests ...)` list, then:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R MetricAnalyticTest --output-on-failure
```

Expected: all nine pass.

- [ ] **Step 3: Triage any failure before changing the assertion**

A Tier 1 failure means one of two things and you must decide which before touching anything:

- **The assertion is wrong** (e.g. the EDIAm bounds are `[0, 1]` not `[-1, 1]`, or `coverage` skips a sigma of 0.0). Fix the test, note the real bound in a comment.
- **The implementation is wrong.** This is a genuine correctness bug. **Do not fix it in Phase 1** — Phase 1 is neutral. Mark the test `GTEST_SKIP() << "deferred to Phase 2: <one-line description>";` at the top of the test body, keep the assertion code beneath it so it is not lost, and record the finding for the correctness phase.

Never weaken an assertion to make it pass. A tolerance widened from `1e-9` to `1e-2` to accommodate a real bug is worse than no test.

- [ ] **Step 4: Commit**

```bash
git add tests/cpp/test_metric_analytic.cpp tests/cpp/CMakeLists.txt
git commit -m "test: add Tier 1 analytic property tests for the five metrics"
```

---

### Task 4: Metric pin generator and characterization tests

**Risk tier:** high — durable-record writer. `generate_pins.cpp` emits `tests/cpp/pin_values.h`, a committed record that every later task is measured against; a pin generated from the wrong binary silently voids the whole phase's neutrality claim, and no downstream check can detect it.

**Files:**
- Create: `tests/cpp/generate_pins.cpp`
- Create: `tests/cpp/pin_values.h` (generated by Step 3, then committed)
- Create: `tests/cpp/test_metric_characterization.cpp`
- Modify: `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `tests/cpp/fixtures.h` (Task 2).
- Produces: `tests/cpp/pin_values.h`, a header defining `namespace MaptitudePins { constexpr double <NAME> = <value>; }` for each pinned scalar, and the CMake target `maptitude_pin_generator`. Task 5 extends the same generator and header. Task 17 re-runs it.

**The critical ordering rule.** The generator must be built and run against the **pre-fix** library — that is, at this point in the plan, before any of Tasks 7-16 land. Committing `pin_values.h` here is what turns "we did not change behavior" from an assertion into a test. If you find yourself generating pins after a fix, stop: the pin is worthless. Recovering means getting back to a pre-fix build, and the safe route in this dirty working tree is a second checkout, not a stash — the tree carries six unrelated uncommitted files that a stash would sweep up:

```bash
git worktree add /tmp/maptitude-prefix <commit-before-the-fix>
```

Build the generator there, run it, copy the resulting `pin_values.h` back, then `git worktree remove /tmp/maptitude-prefix`.

**The duplication between the generator and the test is deliberate. Do not
factor it out.** `generate_pins.cpp` and `test_metric_characterization.cpp` each
build their own fixture inputs, and the two setups are near-identical by design.
Hoisting them into a shared helper would let one edit move the pin and the
assertion together, which is exactly the failure a pin exists to catch: the test
would keep passing while the number it guards silently changed. The two copies
must be able to disagree. A reviewer reading this as copy-paste duplication is
reading it correctly and should be pointed back at this paragraph, not
accommodated. (`tests/cpp/fixtures.h` from Task 2 is a different thing: it
supplies the *molecule and grid builders* that both sides call, and those are
shared on purpose. What must stay duplicated is the per-pin wiring — which
builder, which options object, which field is read.)

**Tolerance:** relative `1e-12` for metrics (spec Section 3.2). Values are printed at `std::setprecision(17)`, which round-trips an IEEE-754 double exactly.

- [ ] **Step 1: Write the pin generator**

Create `tests/cpp/generate_pins.cpp`:

```cpp
/// Prints a complete pin_values.h to stdout.
///
/// Run before any behavior-changing fix; commit the output. The characterization
/// tests then fail loudly on any numeric drift. Regenerating this file is only
/// correct when a drift has been reviewed and accepted as one of the documented
/// exceptions in the Phase 1 spec.
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "maptitude/CoverageOptions.h"
#include "maptitude/Metric.h"
#include "maptitude/QScoreOptions.h"
#include "maptitude/RsccOptions.h"
#include "maptitude/RsrOptions.h"

#include "fixtures.h"

using namespace Maptitude;
using namespace MaptitudeTest;

namespace {

constexpr double HALF_WIDTH = 6.0;
constexpr double SPACING = 0.5;
constexpr double RESOLUTION = 2.0;

void Emit(const std::string& name, double value) {
    std::cout << "constexpr double " << name << " = " << std::setprecision(17) << value << ";\n";
}

OESystem::OEScalarGrid ObsGrid() {
    return MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING);
}

OESystem::OEScalarGrid CalcGrid() {
    return MakeGaussianGrid(0.25, -0.1, 0.15, 1.1, HALF_WIDTH, SPACING);
}

void EmitMetricPins() {
    const OESystem::OEScalarGrid obs = ObsGrid();
    const OESystem::OEScalarGrid calc = CalcGrid();

    {
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("RSCC_CARBON_BINNED", rscc(mol, obs, RESOLUTION, nullptr, &calc).overall);
    }
    {
        RsccOptions options;
        options.SetAtomRadiusMethod(AtomRadius::FIXED);
        options.SetFixedAtomRadius(1.5);
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("RSCC_CARBON_FIXED", rscc(mol, obs, RESOLUTION, nullptr, &calc, options).overall);
    }
    {
        RsccOptions options;
        options.SetAtomRadiusMethod(AtomRadius::SCALED);
        options.SetAtomRadiusScaling(1.2);
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("RSCC_CARBON_SCALED", rscc(mol, obs, RESOLUTION, nullptr, &calc, options).overall);
    }
    {
        OEChem::OEGraphMol mol = MakeAtomMol(8, 0.3, 0.0, 0.0);
        Emit("RSCC_OXYGEN_OFFSET", rscc(mol, obs, RESOLUTION, nullptr, &calc).overall);
    }
    {
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("RSR_CARBON_BINNED", rsr(mol, obs, RESOLUTION, nullptr, &calc).overall);
    }
    {
        RsrOptions options;
        options.SetAtomRadiusMethod(AtomRadius::ADAPTIVE);
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("RSR_CARBON_ADAPTIVE", rsr(mol, obs, RESOLUTION, nullptr, &calc, options).overall);
    }
    {
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("QSCORE_CARBON_DEFAULT", qscore(mol, obs, RESOLUTION).overall);
    }
    {
        QScoreOptions options;
        options.SetSigma(0.8);
        options.SetNumPoints(16);
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("QSCORE_CARBON_SIGMA08", qscore(mol, obs, RESOLUTION, nullptr, options).overall);
    }
    {
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("EDIAM_CARBON_DEFAULT", ediam(mol, obs, RESOLUTION).overall);
    }
    {
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("COVERAGE_CARBON_DEFAULT", coverage(mol, obs).overall);
    }
    {
        CoverageOptions options;
        options.SetSigma(0.5);
        OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
        Emit("COVERAGE_CARBON_SIGMA05", coverage(mol, obs, nullptr, options).overall);
    }
}

}  // namespace

int main() {
    std::cout << "// GENERATED by tests/cpp/generate_pins.cpp. Do not hand-edit.\n";
    std::cout << "//\n";
    std::cout << "// Regenerate only when a numeric change has been reviewed and accepted:\n";
    std::cout << "//   cmake --build build-debug --target maptitude_pin_generator\n";
    std::cout << "//   ./build-debug/tests/cpp/maptitude_pin_generator > tests/cpp/pin_values.h\n";
    std::cout << "#ifndef MAPTITUDE_TEST_PIN_VALUES_H\n";
    std::cout << "#define MAPTITUDE_TEST_PIN_VALUES_H\n\n";
    std::cout << "namespace MaptitudePins {\n\n";
    EmitMetricPins();
    std::cout << "\n}  // namespace MaptitudePins\n\n";
    std::cout << "#endif  // MAPTITUDE_TEST_PIN_VALUES_H\n";
    return 0;
}
```

Check each options setter name against its header before building: `RsccOptions.h` has `SetAtomRadiusMethod`, `SetFixedAtomRadius`, `SetAtomRadiusScaling`; `QScoreOptions.h` has `SetSigma`, `SetRadialStep`, `SetMaxRadius`, `SetNumPoints`, `SetNormalizeMap`, `SetIsolatePoints`, `SetRadialSampling`; `CoverageOptions.h` has `SetSigma`. Drop any pin whose setter does not exist rather than inventing one.

`AtomRadius::ADAPTIVE` is used only on the RSR path — that branch is implemented (`src/Metric.cpp:241-251`). Do **not** add an adaptive RSCC pin: the RSCC switch (`src/Metric.cpp:140-147`) has no `ADAPTIVE` branch, and pinning whatever it falls through to would freeze a bug. That gap is deferred to the correctness phase (spec Section 4.4).

- [ ] **Step 2: Register the generator as its own target**

In `tests/cpp/CMakeLists.txt`, after the `maptitude_tests` target:

```cmake
# Standalone: prints pin_values.h. Deliberately not part of maptitude_tests and
# not registered with ctest -- it writes the golden file the tests read.
add_executable(maptitude_pin_generator generate_pins.cpp)
target_link_libraries(maptitude_pin_generator PRIVATE maptitude)
target_include_directories(maptitude_pin_generator PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
```

- [ ] **Step 3: Verify you are on pre-fix code, then generate**

```bash
git status --short
git log --oneline -3
```

Expected: `git status --short` shows the six pre-existing dirty files and nothing
else; no modifications to `src/` or `include/maptitude/` beyond what Tasks 1-3
committed (which touched only build config and tests).

**If any Phase C or D fix is present, do not stash and do not check out.** The
tree carries six unrelated uncommitted files that either command would sweep up.
Use the scratch worktree described above this step's Interfaces block:

```bash
git worktree add /tmp/maptitude-prefix <last-commit-before-the-fix>
cmake -S /tmp/maptitude-prefix -B /tmp/maptitude-prefix/build \
      -DCMAKE_BUILD_TYPE=Debug \
      -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal \
      -DPython3_EXECUTABLE=/Users/johnss51/Development/cpp/maptitude/.venv/bin/python
cmake --build /tmp/maptitude-prefix/build --target maptitude_pin_generator -j
/tmp/maptitude-prefix/build/tests/cpp/maptitude_pin_generator > tests/cpp/pin_values.h
git worktree remove /tmp/maptitude-prefix
```

If you cannot identify a clean pre-fix commit, stop and ask rather than
guessing — a pin generated from the wrong tree is undetectable downstream and
voids the whole phase.

```bash
cmake --build build-debug --target maptitude_pin_generator -j
./build-debug/tests/cpp/maptitude_pin_generator > tests/cpp/pin_values.h
cat tests/cpp/pin_values.h
```

Expected: eleven `constexpr double` lines with 17-digit values, no `nan`, no `inf`. A `nan` means the fixture geometry does not overlap the scoring radius — widen `HALF_WIDTH` or move the atom, regenerate, and note the change.

- [ ] **Step 4: Write the characterization test**

Create `tests/cpp/test_metric_characterization.cpp`. It must mirror the generator's inputs exactly — same grids, same options, same atoms. Factor the shared setup into file-local helpers so the two files cannot drift silently:

```cpp
/// Tier 2 characterization ("pin") tests.
///
/// These assert only that today's numbers equal yesterday's. They encode no
/// claim of correctness. A failure here during Phase 1 means a fix changed a
/// score -- reconcile it against the documented exceptions in the spec before
/// regenerating pin_values.h.
#include <gtest/gtest.h>

#include "maptitude/CoverageOptions.h"
#include "maptitude/Metric.h"
#include "maptitude/QScoreOptions.h"
#include "maptitude/RsccOptions.h"
#include "maptitude/RsrOptions.h"

#include "fixtures.h"
#include "pin_values.h"

using namespace Maptitude;
using namespace MaptitudeTest;

namespace {

constexpr double HALF_WIDTH = 6.0;
constexpr double SPACING = 0.5;
constexpr double RESOLUTION = 2.0;
constexpr double PIN_RELATIVE_TOLERANCE = 1e-12;

OESystem::OEScalarGrid ObsGrid() {
    return MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, HALF_WIDTH, SPACING);
}

OESystem::OEScalarGrid CalcGrid() {
    return MakeGaussianGrid(0.25, -0.1, 0.15, 1.1, HALF_WIDTH, SPACING);
}

/// Compare against a pinned value with a relative tolerance, falling back to an
/// absolute comparison when the pin is at or near zero.
void ExpectPinned(double actual, double pinned) {
    const double scale = std::max(1.0, std::abs(pinned));
    EXPECT_NEAR(actual, pinned, PIN_RELATIVE_TOLERANCE * scale);
}

}  // namespace

TEST(MetricCharacterizationTest, RsccCarbonBinned) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OEScalarGrid obs = ObsGrid();
    const OESystem::OEScalarGrid calc = CalcGrid();
    ExpectPinned(rscc(mol, obs, RESOLUTION, nullptr, &calc).overall, MaptitudePins::RSCC_CARBON_BINNED);
}

TEST(MetricCharacterizationTest, RsccCarbonFixed) {
    RsccOptions options;
    options.SetAtomRadiusMethod(AtomRadius::FIXED);
    options.SetFixedAtomRadius(1.5);
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OEScalarGrid obs = ObsGrid();
    const OESystem::OEScalarGrid calc = CalcGrid();
    ExpectPinned(rscc(mol, obs, RESOLUTION, nullptr, &calc, options).overall,
                 MaptitudePins::RSCC_CARBON_FIXED);
}

TEST(MetricCharacterizationTest, RsccCarbonScaled) {
    RsccOptions options;
    options.SetAtomRadiusMethod(AtomRadius::SCALED);
    options.SetAtomRadiusScaling(1.2);
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OEScalarGrid obs = ObsGrid();
    const OESystem::OEScalarGrid calc = CalcGrid();
    ExpectPinned(rscc(mol, obs, RESOLUTION, nullptr, &calc, options).overall,
                 MaptitudePins::RSCC_CARBON_SCALED);
}

TEST(MetricCharacterizationTest, RsccOxygenOffset) {
    OEChem::OEGraphMol mol = MakeAtomMol(8, 0.3, 0.0, 0.0);
    const OESystem::OEScalarGrid obs = ObsGrid();
    const OESystem::OEScalarGrid calc = CalcGrid();
    ExpectPinned(rscc(mol, obs, RESOLUTION, nullptr, &calc).overall, MaptitudePins::RSCC_OXYGEN_OFFSET);
}

TEST(MetricCharacterizationTest, RsrCarbonBinned) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OEScalarGrid obs = ObsGrid();
    const OESystem::OEScalarGrid calc = CalcGrid();
    ExpectPinned(rsr(mol, obs, RESOLUTION, nullptr, &calc).overall, MaptitudePins::RSR_CARBON_BINNED);
}

TEST(MetricCharacterizationTest, RsrCarbonAdaptive) {
    RsrOptions options;
    options.SetAtomRadiusMethod(AtomRadius::ADAPTIVE);
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OEScalarGrid obs = ObsGrid();
    const OESystem::OEScalarGrid calc = CalcGrid();
    ExpectPinned(rsr(mol, obs, RESOLUTION, nullptr, &calc, options).overall,
                 MaptitudePins::RSR_CARBON_ADAPTIVE);
}

TEST(MetricCharacterizationTest, QScoreCarbonDefault) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    ExpectPinned(qscore(mol, ObsGrid(), RESOLUTION).overall, MaptitudePins::QSCORE_CARBON_DEFAULT);
}

TEST(MetricCharacterizationTest, QScoreCarbonSigma08) {
    QScoreOptions options;
    options.SetSigma(0.8);
    options.SetNumPoints(16);
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    ExpectPinned(qscore(mol, ObsGrid(), RESOLUTION, nullptr, options).overall,
                 MaptitudePins::QSCORE_CARBON_SIGMA08);
}

TEST(MetricCharacterizationTest, EdiamCarbonDefault) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    ExpectPinned(ediam(mol, ObsGrid(), RESOLUTION).overall, MaptitudePins::EDIAM_CARBON_DEFAULT);
}

TEST(MetricCharacterizationTest, CoverageCarbonDefault) {
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    ExpectPinned(coverage(mol, ObsGrid()).overall, MaptitudePins::COVERAGE_CARBON_DEFAULT);
}

TEST(MetricCharacterizationTest, CoverageCarbonSigma05) {
    CoverageOptions options;
    options.SetSigma(0.5);
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    ExpectPinned(coverage(mol, ObsGrid(), nullptr, options).overall,
                 MaptitudePins::COVERAGE_CARBON_SIGMA05);
}
```

Add `#include <algorithm>` and `#include <cmath>` if the compiler needs them for `std::max` / `std::abs`.

- [ ] **Step 5: Register, build, and confirm every pin passes**

Add `test_metric_characterization.cpp` to `add_executable(maptitude_tests ...)`, then:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R MetricCharacterizationTest --output-on-failure
```

Expected: eleven tests pass. A failure here means the test and the generator disagree about their inputs — fix the mismatch; do not regenerate the pins to paper over it.

- [ ] **Step 6: Prove the pins actually bite**

A pin suite that cannot fail is not a pin suite. Perturb one value and confirm
the corresponding test goes red.

Take a copy first, so restoring is a file move and never a git operation — the
repository owner prohibits `git checkout -- <file>`, `git reset --hard`, and
`git clean`, and at this point `pin_values.h` is untracked anyway, so a
checkout would not restore it:

```bash
cp tests/cpp/pin_values.h /tmp/pin_values.h.bak
```

Edit `tests/cpp/pin_values.h` and add `1e-6` to the `RSCC_CARBON_BINNED`
literal. Rebuild and run just that test:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R MetricCharacterizationTest.RsccCarbonBinned --output-on-failure
```

Expected: FAIL, with the reported delta close to `1e-6`.

Restore and confirm green again:

```bash
mv /tmp/pin_values.h.bak tests/cpp/pin_values.h
cmake --build build-debug -j
ctest --test-dir build-debug -R MetricCharacterizationTest --output-on-failure
```

Expected: all eleven pass. Regenerating with
`./build-debug/tests/cpp/maptitude_pin_generator > tests/cpp/pin_values.h` is
an equally valid restore, since nothing has been fixed yet and the generator is
still reading the unmodified library — but the file copy is the one that stays
correct later in the plan, so prefer it.

- [ ] **Step 7: Commit**

```bash
git add tests/cpp/generate_pins.cpp tests/cpp/pin_values.h tests/cpp/test_metric_characterization.cpp tests/cpp/CMakeLists.txt
git commit -m "test: pin current metric values before behavior-preserving fixes"
```

---

### Task 5: DensityCalculator characterization tests

**Risk tier:** high — durable-record writer, same rubric clause as Task 4. This task extends `generate_pins.cpp` and rewrites the committed `pin_values.h`. `src/DensityCalculator.cpp` is 628 lines with zero existing C++ tests and is where the FFTW RAII surgery (Task 15) lands; a wrong FC pin makes that refactor look neutral when it is not.

**Files:**
- Create: `tests/cpp/test_density_calculator_characterization.cpp`
- Modify: `tests/cpp/generate_pins.cpp`
- Modify: `tests/cpp/pin_values.h` (regenerate)
- Modify: `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `tests/cpp/fixtures.h`, `MaptitudePins::` from Task 4.
- Produces: additional pins `FC_ORTHORHOMBIC_*` and `FC_MONOCLINIC_*`. **Task 9 converts the monoclinic pin test into an `EXPECT_THROW`** — it exists precisely to make that capability regression visible as a deliberate, reviewed change rather than a silent one.

**Tolerance:** relative `1e-6` for `fc_density`, not `1e-12` (spec Section 3.2). The pipeline runs five FFTW plans and an OpenMP-parallel structure-factor summation; while the accumulation order is deterministic (thread-local `re`/`im` accumulators, per-element writes), FFTW's `FFTW_ESTIMATE` planner may select different codelets across machines and library builds.

**Signature to call**, verified against `include/maptitude/DensityCalculator.h`:

```cpp
DensityCalculator(const UnitCell& cell, const std::vector<SymOp>& symops);

OESystem::OEScalarGrid* Calculate(
    OEChem::OEMolBase& mol,
    const OESystem::OEScalarGrid& obs_grid,
    double resolution,
    const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* mask = nullptr,
    double k_sol = 0.35,
    double b_sol = 46.0,
    bool include_h = false,
    unsigned int n_scale_shells = 1) const;
```

The last five parameters have defaults, so `calc.Calculate(mol, obs, 2.0)` is a complete call and is what the pins use. **The caller owns the returned pointer** — wrap it in a `std::unique_ptr` at every call site. The returned grid has the same dimensions and spacing as `obs_grid`.

**The duplication between the generator and the test is deliberate. Do not
factor it out.** As in Task 4, the fixture setup in `generate_pins.cpp` and in
`test_density_calculator_characterization.cpp` is near-identical on purpose and
must stay that way. The test's whole value is that its inputs were written
independently of the generator's: a shared helper would let one edit move the
pin and the assertion in lockstep, and the pin would go on passing while the
number it guards changed. This is the point at which the requirement "it must
mirror the generator's inputs exactly — same grids, same options, same atoms"
below means *mirror by transcription*, not *mirror by sharing a function*. A
reviewer flagging it as verbatim duplication should be pointed at this
paragraph. (`tests/cpp/fixtures.h` remains shared; what stays duplicated is the
per-pin wiring.)

- [ ] **Step 1: Confirm the signature has not drifted**

```bash
grep -n "OEScalarGrid\* Calculate" -A 10 include/maptitude/DensityCalculator.h
```

Expected: the eight-parameter declaration above. If it differs, update every `Calculate` call in this task and in Task 15 to match.

- [ ] **Step 2: Add Fc pins to the generator**

In `tests/cpp/generate_pins.cpp`, add these includes:

```cpp
#include "maptitude/DensityCalculator.h"
#include "maptitude/SymOp.h"
#include "maptitude/UnitCell.h"
```

and a second emitter, called from `main()` after `EmitMetricPins()`:

```cpp
/// Reduce a grid to a few scalars so a pin can detect any change in the map
/// without committing a multi-megabyte golden file.
void EmitGridSummary(const std::string& prefix, const OESystem::OEScalarGrid& grid) {
    double sum = 0.0, sum_sq = 0.0;
    double lo = grid[0], hi = grid[0];
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        const double v = grid[i];
        sum += v;
        sum_sq += v * v;
        lo = std::min(lo, v);
        hi = std::max(hi, v);
    }
    Emit(prefix + "_SUM", sum);
    Emit(prefix + "_SUM_SQ", sum_sq);
    Emit(prefix + "_MIN", lo);
    Emit(prefix + "_MAX", hi);
}

void EmitFcPins() {
    // P1 in an orthorhombic cell: the only geometry Phase 1 keeps supporting.
    UnitCell ortho(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");

    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
    DensityCalculator calc(ortho, symops);
    OESystem::OEScalarGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 6.0, 0.5);
    std::unique_ptr<OESystem::OEScalarGrid> fc(calc.Calculate(mol, obs, 2.0));
    EmitGridSummary("FC_ORTHORHOMBIC", *fc);

    // Monoclinic: produces numbers today. Task 9 makes this throw CellError.
    // The pin exists so that regression is a reviewed change, not a silent one.
    UnitCell mono(20.0, 25.0, 30.0, 90.0, 105.0, 90.0);
    OEChem::OEGraphMol mol2 = MakeAtomMol(6, 5.0, 5.0, 5.0);
    DensityCalculator calc2(mono, symops);
    std::unique_ptr<OESystem::OEScalarGrid> fc2(calc2.Calculate(mol2, obs, 2.0));
    EmitGridSummary("FC_MONOCLINIC", *fc2);
}
```

Add `#include <memory>`, `#include <algorithm>`, and `#include <vector>` to the generator.

- [ ] **Step 3: Regenerate the pins**

```bash
cmake --build build-debug --target maptitude_pin_generator -j
./build-debug/tests/cpp/maptitude_pin_generator > tests/cpp/pin_values.h
grep FC_ tests/cpp/pin_values.h
```

Expected: eight new `FC_*` constants, no `nan`, no `inf`, and `FC_ORTHORHOMBIC_SUM != FC_MONOCLINIC_SUM` (if they are equal, the cell angles are not reaching the calculation and the monoclinic pin is not testing what it claims).

Time this run. `Calculate` on a 20x25x30 cell at 2.0 Angstrom resolution should complete in seconds. If it takes minutes, shrink the cell rather than accepting a slow test.

- [ ] **Step 4: Write the characterization test**

Create `tests/cpp/test_density_calculator_characterization.cpp`, mirroring the generator exactly:

```cpp
/// Tier 2 pins for the structure-factor pipeline.
///
/// src/DensityCalculator.cpp had no C++ coverage before Phase 1. These pins are
/// what make the FFTW RAII conversion verifiable. Tolerance is relative 1e-6,
/// not 1e-12: FFTW_ESTIMATE may pick different codelets across builds.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

#include "maptitude/DensityCalculator.h"
#include "maptitude/SymOp.h"
#include "maptitude/UnitCell.h"

#include "fixtures.h"
#include "pin_values.h"

using namespace Maptitude;
using namespace MaptitudeTest;

namespace {

constexpr double FC_RELATIVE_TOLERANCE = 1e-6;

struct GridSummary {
    double sum = 0.0;
    double sum_sq = 0.0;
    double min = 0.0;
    double max = 0.0;
};

GridSummary Summarize(const OESystem::OEScalarGrid& grid) {
    GridSummary s;
    s.min = grid[0];
    s.max = grid[0];
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        const double v = grid[i];
        s.sum += v;
        s.sum_sq += v * v;
        s.min = std::min(s.min, v);
        s.max = std::max(s.max, v);
    }
    return s;
}

void ExpectPinned(double actual, double pinned) {
    const double scale = std::max(1.0, std::abs(pinned));
    EXPECT_NEAR(actual, pinned, FC_RELATIVE_TOLERANCE * scale);
}

}  // namespace

TEST(DensityCalculatorCharacterizationTest, OrthorhombicP1) {
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
    OESystem::OEScalarGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 6.0, 0.5);

    DensityCalculator calc(cell, symops);
    std::unique_ptr<OESystem::OEScalarGrid> fc(calc.Calculate(mol, obs, 2.0));
    ASSERT_NE(fc, nullptr);

    const GridSummary s = Summarize(*fc);
    ExpectPinned(s.sum, MaptitudePins::FC_ORTHORHOMBIC_SUM);
    ExpectPinned(s.sum_sq, MaptitudePins::FC_ORTHORHOMBIC_SUM_SQ);
    ExpectPinned(s.min, MaptitudePins::FC_ORTHORHOMBIC_MIN);
    ExpectPinned(s.max, MaptitudePins::FC_ORTHORHOMBIC_MAX);
}

// Task 9 replaces this test's body with an EXPECT_THROW(..., CellError). Until
// then it pins today's monoclinic output so the regression is deliberate.
TEST(DensityCalculatorCharacterizationTest, MonoclinicProducesNumbersToday) {
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 105.0, 90.0);
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
    OESystem::OEScalarGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 6.0, 0.5);

    DensityCalculator calc(cell, symops);
    std::unique_ptr<OESystem::OEScalarGrid> fc(calc.Calculate(mol, obs, 2.0));
    ASSERT_NE(fc, nullptr);

    const GridSummary s = Summarize(*fc);
    ExpectPinned(s.sum, MaptitudePins::FC_MONOCLINIC_SUM);
    ExpectPinned(s.sum_sq, MaptitudePins::FC_MONOCLINIC_SUM_SQ);
    ExpectPinned(s.min, MaptitudePins::FC_MONOCLINIC_MIN);
    ExpectPinned(s.max, MaptitudePins::FC_MONOCLINIC_MAX);
}
```

Both tests call `Calculate` with the same three arguments the generator uses, letting the five defaulted parameters apply.

- [ ] **Step 5: Register, build, run**

Add `test_density_calculator_characterization.cpp` to `add_executable(maptitude_tests ...)`:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R DensityCalculatorCharacterizationTest --output-on-failure
```

Expected: both pass.

- [ ] **Step 6: Check for run-to-run nondeterminism before trusting the pin**

```bash
ctest --test-dir build-debug -R DensityCalculatorCharacterizationTest --output-on-failure --repeat until-fail:5
```

Expected: five consecutive passes. If it flakes, the OpenMP reduction is not as order-stable as it appears — rerun with `OMP_NUM_THREADS=1` to confirm the cause, and if threading is the source, widen the tolerance to `1e-4` and record why in a comment. Do not delete the pin; a loose pin still catches a structural change.

- [ ] **Step 7: Measure what the pin corpus actually covers**

Spec Section 8 names the central risk of this whole approach: "1,363 untested lines means some paths will have no pin, and a safety fix could move a number in one of them unnoticed." The stated mitigation is **coverage-guided pin selection** — measure now, while the library is still unmodified, so Task 17 knows which drifts it could not have detected.

This is the last task that adds pins, so the report covers Tasks 2 through 5 together. Configure a throwaway instrumented build rather than changing `CMakeLists.txt`:

```bash
cmake -S . -B build-coverage -DMAPTITUDE_BUILD_TESTS=ON -DCMAKE_BUILD_TYPE=Debug \
  -DOPENEYE_ROOT="${OPENEYE_ROOT}" -DMAPTITUDE_BUILD_PYTHON=OFF \
  -DCMAKE_CXX_FLAGS="-fprofile-instr-generate -fcoverage-mapping" \
  -DCMAKE_EXE_LINKER_FLAGS="-fprofile-instr-generate"
cmake --build build-coverage -j
```

This is a bare configure, so it reads no preset — see the Global Constraints
entry on ad-hoc configures. `OPENEYE_ROOT` comes from the export in Task 1
Step 5; if configure fails at `find_package(OpenEye REQUIRED)`, that export is
missing from this shell. Then run the suite and report per-file line coverage of
`src/`:

```bash
LLVM_PROFILE_FILE=build-coverage/maptitude.profraw ./build-coverage/tests/cpp/maptitude_tests
xcrun llvm-profdata merge -sparse build-coverage/maptitude.profraw -o build-coverage/maptitude.profdata
xcrun llvm-cov report ./build-coverage/tests/cpp/maptitude_tests \
  -instr-profile=build-coverage/maptitude.profdata src/
```

On Linux, drop `xcrun` and use the `llvm-profdata`/`llvm-cov` matching your clang, or build with `--coverage` and use `gcovr -r . --filter src/` instead.

Record the result in the commit message of Step 8: the overall `src/` line-coverage percentage and the names of every file under 40 percent. Then spend one pass adding pins for the largest reachable gap that an existing fixture can drive — typically another `Emit` line in `generate_pins.cpp` for a metric variant, not a new fixture. Stop after one pass; the goal is targeted improvement, not exhaustiveness.

Do not gate the task on a coverage number. Spec Section 8 is explicit that the pins "raise confidence substantially; they do not establish neutrality as a theorem." An honest, recorded gap list is the deliverable. Delete `build-coverage/` afterwards and confirm it is not committed — `.gitignore` covers `build*/` only if the existing pattern is a wildcard, so check with `git status --short`.

- [ ] **Step 8: Commit**

```bash
git add tests/cpp/generate_pins.cpp tests/cpp/pin_values.h tests/cpp/test_density_calculator_characterization.cpp tests/cpp/CMakeLists.txt
git commit -m "test: pin DensityCalculator output before the FFTW refactor"
```

Put the coverage figures from Step 7 in the commit body so Task 17 can find them with `git log`.

---

### Task 6: Tier 3 real-format map smoke test

**Risk tier:** standard — new committed binary fixture plus a new test that exercises the OpenEye CCP4 reader; the synthetic fixtures never touch the real file path.

**Files:**
- Create: `tests/data/make_test_map.py`
- Create: `tests/data/test_map.ccp4`
- Create: `tests/cpp/test_grid_io.cpp`
- Modify: `tests/cpp/CMakeLists.txt`
- Modify: `.gitignore` (only if a wildcard currently excludes `*.ccp4`)

**Interfaces:**
- Consumes: `tests/cpp/fixtures.h` for the molecule.
- Produces: the CMake-defined macro `MAPTITUDE_TEST_DATA_DIR` giving the test the absolute path to `tests/data/`.

**Why a C++ test, not Python.** The new CI job added in Task 18 runs `ctest`. A Python-only real-data test would not run there. Spec Section 3.3 requires this be a C++ test.

**Why `OESystem::OEReadGrid`.** Verified present in the 2026.1.0 install at `include/oegrid/api/oegrid/grid_functions.h:44-64`:

```cpp
bool OEWriteGrid(const std::string &filename, const OESystem::OEScalarGrid &grid);
bool OEReadGrid(const std::string &filename, OESystem::OEScalarGrid &grid);
```

Note the namespace: these are declared in a header under `oegrid/` but live in `namespace OESystem`. `OEGridFileType::CCP4 = 3` (`include/oegrid/api/oegrid/gridtypes.h:30`) is available for the stream overloads if the extension-based dispatch does not pick CCP4 up. No new link dependency is needed — `CMakeLists.txt:86-94` puts `OpenEye::OEGrid` on `maptitude`'s PUBLIC interface, and `maptitude_tests` links `maptitude`.

- [ ] **Step 1: Write the fixture generator**

Create `tests/data/make_test_map.py`:

```python
"""Regenerate the committed CCP4 test map.

The output is committed so tests do not depend on a Python toolchain. Rerun only
if the fixture needs to change::

    .venv/bin/python tests/data/make_test_map.py
"""

from __future__ import annotations

import math
from pathlib import Path

from openeye import oechem, oegrid


def build_map(path: Path) -> None:
    """Write a small Gaussian density map in CCP4 format.

    :param path: Destination file. Overwritten if it exists.
    """
    half_width = 5.0
    spacing = 0.5
    minmax = oechem.OEDoubleArray([-half_width] * 3 + [half_width] * 3)
    grid = oegrid.OEScalarGrid(minmax, spacing)

    sigma = 1.2
    two_sigma_sq = 2.0 * sigma * sigma
    for i in range(grid.GetSize()):
        x, y, z = grid.ElementToSpatialCoord(i)
        grid.SetValue(i, math.exp(-(x * x + y * y + z * z) / two_sigma_sq))

    if not oegrid.OEWriteGrid(str(path), grid):
        raise RuntimeError(f"OEWriteGrid failed for {path}")


if __name__ == "__main__":
    build_map(Path(__file__).parent / "test_map.ccp4")
```

Every call above was checked against the installed 2026.1.0 Python bindings:
`ElementToSpatialCoord(i)` returns a 3-tuple of floats, `SetValue(i, value)`
takes an element index and a value, and `OEWriteGrid(filename: str, grid:
OEScalarGrid) -> bool` infers CCP4 from the `.ccp4` extension. Do not
substitute a list for the `minmax` argument — the list form has no matching
overload and raises `TypeError` before the script does anything.

- [ ] **Step 2: Generate and inspect the fixture**

```bash
mkdir -p tests/data
.venv/bin/python tests/data/make_test_map.py
ls -l tests/data/test_map.ccp4
```

Expected: a file of a few hundred kilobytes. If it exceeds ~2 MB, shrink `half_width` or coarsen `spacing` — this is going into git history permanently.

- [ ] **Step 3: Make sure the fixture is not gitignored**

```bash
git check-ignore -v tests/data/test_map.ccp4
```

Expected: no output (not ignored). If a rule matches, add a negation to `.gitignore`:

```gitignore
!tests/data/test_map.ccp4
```

- [ ] **Step 4: Expose the data directory to the test**

In `tests/cpp/CMakeLists.txt`:

```cmake
target_compile_definitions(maptitude_tests
    PRIVATE MAPTITUDE_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../data")
```

- [ ] **Step 5: Write the smoke test**

Create `tests/cpp/test_grid_io.cpp`:

```cpp
/// Tier 3: exercise the real CCP4 file path.
///
/// The synthetic fixtures build grids in memory and never touch a reader. This
/// test is the only coverage of OEReadGrid and of scoring against a map that
/// came off disk.
#include <gtest/gtest.h>

#include <string>

#include <oegrid.h>
#include <oesystem.h>

#include "maptitude/Metric.h"

#include "fixtures.h"

using namespace Maptitude;
using namespace MaptitudeTest;

namespace {
std::string TestMapPath() {
    return std::string(MAPTITUDE_TEST_DATA_DIR) + "/test_map.ccp4";
}
}  // namespace

TEST(GridIoTest, ReadsCommittedCcp4Map) {
    OESystem::OEScalarGrid grid;
    ASSERT_TRUE(OESystem::OEReadGrid(TestMapPath(), grid)) << "failed to read " << TestMapPath();

    EXPECT_GT(grid.GetSize(), 0u);
    EXPECT_GT(grid.GetXDim(), 1u);
    EXPECT_GT(grid.GetYDim(), 1u);
    EXPECT_GT(grid.GetZDim(), 1u);
    EXPECT_GT(grid.GetSpacing(), 0.0);
}

TEST(GridIoTest, ScoresAgainstAMapReadFromDisk) {
    OESystem::OEScalarGrid grid;
    ASSERT_TRUE(OESystem::OEReadGrid(TestMapPath(), grid));

    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    DensityScoreResult result = qscore(mol, grid, 2.0);

    // A smoke test, not a pin: assert only that a real map produces a finite,
    // in-range score through the full scoring path.
    EXPECT_TRUE(std::isfinite(result.overall));
    EXPECT_GE(result.overall, -1.0);
    EXPECT_LE(result.overall, 1.0);
    EXPECT_FALSE(result.by_atom.empty());
}
```

Add `#include <cmath>` for `std::isfinite`. If `OEReadGrid` does not resolve, confirm the namespace by grepping the installed header:

```bash
grep -rn "OEReadGrid" "$OPENEYE_ROOT/include/oegrid/api/oegrid/grid_functions.h"
```

- [ ] **Step 6: Register, build, run**

Add `test_grid_io.cpp` to `add_executable(maptitude_tests ...)`:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R GridIoTest --output-on-failure
```

Expected: both pass.

- [ ] **Step 7: Commit**

```bash
git add tests/data/make_test_map.py tests/data/test_map.ccp4 tests/cpp/test_grid_io.cpp tests/cpp/CMakeLists.txt
git commit -m "test: add real-format CCP4 map fixture and smoke test"
```

- [ ] **Step 8: Establish the Phase B baseline**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: everything green. **Write the total test count down.** Every task from here to Task 17 must keep this number of passing tests, with only the documented exceptions changing. This is the neutrality baseline.

---

## Phase C — The error contract (spec Section 5, sequencing step 3)

This lands before the safety fixes because Tasks 8 and 9 throw `CellError`, which does not exist yet.

### Task 7: Typed exceptions across the C++/Python boundary

**Risk tier:** high — hand-written SWIG `%init` C code manipulating `PyObject*` lifetimes and module state. A refcount or ordering mistake here corrupts the interpreter at import, and the `%exception` rewrite touches every wrapped function in the library.

**Files:**
- Modify: `include/maptitude/Error.h`
- Modify: `swig/maptitude.i:5-28` (header block), new `%init` block, `swig/maptitude.i:406-420` (`%exception`), new `%pythoncode` alias block
- Modify: `python/maptitude/__init__.py:568-629` (import block) and `:652-693` (`__all__`)
- Test: `tests/python/test_exceptions.py` (create)

This task declares `CellError` but does not test it from C++. `tests/cpp/test_input_validation.cpp` is created by **Task 8**, which is what first throws it. Do not create that file here.

**Interfaces:**
- Consumes: nothing.
- Produces:
  - C++: `Maptitude::CellError : public std::runtime_error`, declared in `maptitude/Error.h`. Tasks 8 and 9 throw it. Task 10's `QScoreOptions` setters deliberately do **not** — they are header-only setters outside the `%exception` block's reach, so they throw `std::invalid_argument`, which SWIG's default handler surfaces as `RuntimeError`.
  - Python: `maptitude.MaptitudeError` (base, derives from `Exception`), and `maptitude.StructureError`, `maptitude.GridError`, `maptitude.SymOpError`, `maptitude.CellError`, each deriving from `MaptitudeError`.

**What is wrong today.** `swig/maptitude.i:406-420` collapses three distinct C++ exception types into one Python type:

```c
catch (const Maptitude::StructureError& e) { SWIG_exception(SWIG_ValueError, e.what()); }
catch (const Maptitude::GridError& e)      { SWIG_exception(SWIG_ValueError, e.what()); }
catch (const Maptitude::SymOpError& e)     { SWIG_exception(SWIG_ValueError, e.what()); }
```

All three become `ValueError`. A caller cannot distinguish "your molecule is malformed" from "your grid geometry is wrong" without string-matching the message. Callers who need that distinction today write brittle code; after this task they catch a type.

**Why five steps and not three.** `python/maptitude/maptitude.py:9-11` imports the extension as `_maptitude`. The SWIG proxy module does **not** mirror arbitrary extension-module attributes — only what SWIG generates or what a `%pythoncode` block writes. So binding the classes in `%init` (which puts them on `_maptitude`) is necessary but not sufficient: `python/maptitude/__init__.py` imports from `.maptitude`, the proxy. The `%pythoncode` alias block is the link that makes the names visible on the proxy.

The full chain, in order:
1. static `PyObject*` globals in the `%{ %}` header block
2. `%init`: create with `PyErr_NewException`, bind onto the module with `PyModule_AddObject`
3. `%pythoncode`: alias each name from `_maptitude` onto the proxy module
4. `%exception`: raise the specific type with `PyErr_SetString` + `SWIG_fail`
5. re-export from `python/maptitude/__init__.py`

- [ ] **Step 1: Write the failing Python test**

Create `tests/python/test_exceptions.py`:

```python
"""Assert the typed exception hierarchy survives SWIG regeneration.

Each name has to traverse five layers: a C global, a %init binding on the
extension module, a %pythoncode alias onto the SWIG proxy, the %exception
raise site, and the package re-export. A break in any one of them shows up
here.
"""

from __future__ import annotations

import pytest

import maptitude

EXCEPTION_NAMES = ["StructureError", "GridError", "SymOpError", "CellError"]


def test_base_exception_is_exported() -> None:
    assert issubclass(maptitude.MaptitudeError, Exception)


@pytest.mark.parametrize("name", EXCEPTION_NAMES)
def test_exception_is_exported_and_parented(name: str) -> None:
    cls = getattr(maptitude, name)
    assert issubclass(cls, maptitude.MaptitudeError)
    assert issubclass(cls, Exception)


@pytest.mark.parametrize("name", EXCEPTION_NAMES + ["MaptitudeError"])
def test_exception_is_in_dunder_all(name: str) -> None:
    assert name in maptitude.__all__


def test_grid_error_is_raised_with_its_own_type() -> None:
    """rscc without a calc_grid raises GridError, not a bare ValueError."""
    oechem = pytest.importorskip("openeye.oechem")
    oegrid = pytest.importorskip("openeye.oegrid")

    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, (0.0, 0.0, 0.0))
    grid = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 0.5)

    with pytest.raises(maptitude.GridError):
        maptitude.rscc(mol, grid, 2.0)
```

- [ ] **Step 2: Run it and watch it fail**

```bash
.venv/bin/python -m pytest tests/python/test_exceptions.py -v
```

Expected: FAIL with `AttributeError: module 'maptitude' has no attribute 'MaptitudeError'`.

- [ ] **Step 3: Add `CellError` to the C++ error header**

In `include/maptitude/Error.h`, add alongside the three existing classes, matching their exact shape:

```cpp
/// Thrown when unit-cell parameters are geometrically invalid or describe a
/// lattice this library does not support.
class CellError : public std::runtime_error {
public:
    explicit CellError(const std::string& message) : std::runtime_error(message) {}
};
```

- [ ] **Step 4: Declare the static globals in the SWIG header block**

In `swig/maptitude.i`, inside the existing `%{ ... %}` block at `:5-28`, after the includes:

```c
/* Python exception objects, created in %init. Module-level statics: the
   interpreter owns the references for the life of the process. */
static PyObject* g_maptitude_error = NULL;
static PyObject* g_structure_error = NULL;
static PyObject* g_grid_error = NULL;
static PyObject* g_symop_error = NULL;
static PyObject* g_cell_error = NULL;
```

Also add `#include "maptitude/Error.h"` to that block if it is not already there.

- [ ] **Step 5: Add the `%init` block**

There is currently **no `%init` block anywhere in `swig/maptitude.i`** — create one. Place it after the `%{ %}` header block and before the `%include` directives, so the classes exist before anything else runs:

Route all five through one file-local helper placed in the `%{ %}` block after the statics. `PyModule_AddObjectRef` does **not** steal a reference — unlike `PyModule_AddObject`, which steals on success only — so no `Py_INCREF` is needed and the failure path is a single `Py_DECREF`. It is in the limited API at this project's `cp310` floor: CPython's `modsupport.h` guards it with `#if !defined(Py_LIMITED_API) || Py_LIMITED_API+0 >= 0x030a0000`.

```c
/* Create one exception class and bind it on the module. Returns 0 on success,
   or -1 with a Python error already set. PyModule_AddObjectRef does not steal,
   so on success the module holds its own reference and the one returned by
   PyErr_NewException becomes the static's -- %exception dereferences that
   static long after %init has returned. */
static int MaptitudeAddException(PyObject* module, const char* qualified_name,
                                 const char* attribute_name, PyObject* base,
                                 PyObject** slot) {
    PyObject* created = PyErr_NewException(qualified_name, base, NULL);
    if (created == NULL) {
        return -1;
    }
    if (PyModule_AddObjectRef(module, attribute_name, created) < 0) {
        Py_DECREF(created);
        return -1;
    }
    *slot = created;
    return 0;
}
```

```c
%init %{
    /* SWIG emits this block into SWIG_mod_exec, a Py_mod_exec slot returning
       int -- 0 for success, -1 for failure. Returning NULL here would be 0,
       i.e. a successful import with NULL exception statics. */
    if (MaptitudeAddException(m, "maptitude.MaptitudeError", "MaptitudeError",
                              NULL, &g_maptitude_error) < 0) {
        return -1;
    }
    if (MaptitudeAddException(m, "maptitude.StructureError", "StructureError",
                              g_maptitude_error, &g_structure_error) < 0) {
        return -1;
    }
    if (MaptitudeAddException(m, "maptitude.GridError", "GridError",
                              g_maptitude_error, &g_grid_error) < 0) {
        return -1;
    }
    if (MaptitudeAddException(m, "maptitude.SymOpError", "SymOpError",
                              g_maptitude_error, &g_symop_error) < 0) {
        return -1;
    }
    if (MaptitudeAddException(m, "maptitude.CellError", "CellError",
                              g_maptitude_error, &g_cell_error) < 0) {
        return -1;
    }
%}
```

**The return value is `-1`, not `NULL`.** This is the one thing here that is easy to get wrong and impossible to see from the call site. SWIG 4.5.0 uses multi-phase initialization and emits `%init` into `SWIGINTERN int SWIG_mod_exec(PyObject *m)` — verified in the generated wrapper at `build-debug/swig/maptitudePYTHON_wrap.cxx:34993` and `build/cp310-abi3-macosx_26_0_arm64/swig/maptitudePYTHON_wrap.cxx:37798`. A `Py_mod_exec` slot returns `int`. `return NULL` compiles to `return 0`, which is the *success* value, so every failure path would report a successfully initialized module with NULL statics. There is no `PY_VERSION_HEX` guard to write: the project sets `requires-python = ">=3.11"`, and both the stable-ABI and debug builds emit the same `int` signature.

The module object is named `m` in that function. If the build fails with "`m` was not declared", check the generated wrapper for the actual identifier this SWIG version used and match it.

The dotted names passed to `PyErr_NewException` (`"maptitude.GridError"`) set `__module__`, which is what appears in tracebacks. Use the public package name `maptitude`, not `_maptitude`, even though the object is bound on the extension module — the public name is what users see.

- [ ] **Step 6: Add the `%pythoncode` alias block**

Immediately after the `%exception` block, add:

```python
%pythoncode %{
# The exception classes are created in the extension module's init function.
# SWIG's proxy module does not mirror arbitrary extension attributes, so alias
# them here; python/maptitude/__init__.py re-exports from this module.
MaptitudeError = _maptitude.MaptitudeError
StructureError = _maptitude.StructureError
GridError = _maptitude.GridError
SymOpError = _maptitude.SymOpError
CellError = _maptitude.CellError
%}
```

Confirm the extension-module identifier by reading the head of the generated proxy — `python/maptitude/maptitude.py:9-11` imports it as `_maptitude`. If SWIG generates a different local alias in this configuration, match it.

- [ ] **Step 7: Rewrite the `%exception` block**

Replace the three `SWIG_exception(SWIG_ValueError, ...)` arms at `swig/maptitude.i:406-420`. `SWIG_exception` sets a built-in type; raising a custom class needs `PyErr_SetString` on the global followed by `SWIG_fail`:

```c
%exception {
    try {
        $action
    } catch (const Maptitude::StructureError& e) {
        PyErr_SetString(g_structure_error, e.what());
        SWIG_fail;
    } catch (const Maptitude::GridError& e) {
        PyErr_SetString(g_grid_error, e.what());
        SWIG_fail;
    } catch (const Maptitude::SymOpError& e) {
        PyErr_SetString(g_symop_error, e.what());
        SWIG_fail;
    } catch (const Maptitude::CellError& e) {
        PyErr_SetString(g_cell_error, e.what());
        SWIG_fail;
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
```

Order matters: the four specific catches must precede `const std::exception&`, since all four derive from `std::runtime_error`. Leave the last two arms exactly as they are. Keep `%include "exception.i"` at `:401` — `SWIG_exception` is still used.

- [ ] **Step 8: Re-export from the package**

In `python/maptitude/__init__.py`, add to the `from .maptitude import (` block that starts at `:568`:

```python
    MaptitudeError,
    StructureError,
    GridError,
    SymOpError,
    CellError,
```

and add the same five names to the `__all__` list at `:652-693`. Place them together in a group with a comment so they do not get scattered:

```python
    # Exceptions
    "MaptitudeError",
    "StructureError",
    "GridError",
    "SymOpError",
    "CellError",
```

- [ ] **Step 9: Rebuild and run the Python test**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -m pytest tests/python/test_exceptions.py -v
```

Expected: all pass. `test_grid_error_is_raised_with_its_own_type` exercises the throw at `src/Metric.cpp:117` (`GridError("calc_grid is required (auto-generation not yet supported)")`), which proves the whole five-layer chain end to end, not just the imports.

If the extension segfaults or fails at import, the most likely cause is the `%init` block running before `SWIG_init` has finished setting up `m`. Inspect the generated `swig/maptitudePYTHON_wrap.cxx` (note the `PYTHON` infix) around the `%init` insertion point, and confirm the enclosing function is `SWIGINTERN int SWIG_mod_exec(PyObject *m)` with the failure exits returning `-1`. A silent variant of this failure is worse than a crash: returning `0` from that slot reports a successful import while leaving the exception statics NULL, so a later `PyErr_SetString(g_grid_error, ...)` receives NULL.

- [ ] **Step 10: Confirm the C++ side compiles and nothing drifted**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: the Phase B baseline count, all green. Adding a class to `Error.h` changes no behavior.

- [ ] **Step 11: Commit**

```bash
git add include/maptitude/Error.h swig/maptitude.i python/maptitude/__init__.py tests/python/test_exceptions.py
git commit -m "feat: raise typed exceptions instead of collapsing to ValueError"
```

---

## Phase D — Safety and validation fixes (spec Section 4, sequencing step 3)

### Task 8: Unit-cell validation

**Risk tier:** standard — new public free function plus two call sites; the failure mode if the checks are wrong is a false rejection of valid input.

**Files:**
- Modify: `include/maptitude/UnitCell.h`
- Modify: `src/UnitCell.cpp:13-15`
- Modify: `src/DensityCalculator.cpp:35-37`
- Test: `tests/cpp/test_input_validation.cpp`

**Interfaces:**
- Consumes: `Maptitude::CellError` (Task 7).
- Produces: `void validate_cell(const UnitCell& cell);` declared in `maptitude/UnitCell.h`, in `namespace Maptitude`. Task 9 calls it from the `DensityCalculator` constructor immediately before the orthorhombic check.

**Why a free function and not just the constructor.** `include/maptitude/UnitCell.h:28-33` declares six public mutable members and `:36` declares `UnitCell() = default;`. A default-constructed cell has `a = b = c = 0.0`, which fails a positive-length check — so validating unconditionally in a constructor would break every default construction. And because the members are public, a caller can invalidate a cell after construction. Validation therefore has to be callable at the point of consumption. Validating in the *parameterized* constructor as well is still worth doing: it catches the common case at the earliest point.

**Three ordered, independent checks** (spec Section 4.3). None subsumes another:

1. **Lengths.** `a`, `b`, `c` each finite and strictly positive.
2. **Angles.** `alpha`, `beta`, `gamma` each strictly within `(0, 180)` degrees.
3. **Radicand.** `1 - cos²α - cos²β - cos²γ + 2·cosα·cosβ·cosγ > 0`.

Check 2 does not subsume check 3: `alpha = beta = gamma = 150` are all in range but give a negative radicand (no such lattice exists). Check 3 does not subsume check 2: cosine is not injective, so `cos(200°) == cos(160°)` — a cell recorded with `alpha = 200` passes the radicand test by masquerading as a valid 160-degree cell. Run all three, in this order, so the error message names the most specific cause.

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_input_validation.cpp`:

```cpp
/// Rejection tests for every validation throw site added in Phase 1.
///
/// Named test_input_validation to avoid confusion with the unrelated
/// tests/python/test_validation.py, which validates scores against reference
/// data.
#include <gtest/gtest.h>

#include "maptitude/Error.h"
#include "maptitude/UnitCell.h"

using namespace Maptitude;

TEST(CellValidationTest, AcceptsAWellFormedCell) {
    EXPECT_NO_THROW(validate_cell(UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0)));
    EXPECT_NO_THROW(validate_cell(UnitCell(20.0, 25.0, 30.0, 90.0, 105.0, 90.0)));
    EXPECT_NO_THROW(validate_cell(UnitCell(10.0, 10.0, 10.0, 60.0, 70.0, 80.0)));
}

TEST(CellValidationTest, RejectsNonPositiveLengths) {
    EXPECT_THROW(validate_cell(UnitCell(0.0, 25.0, 30.0, 90.0, 90.0, 90.0)), CellError);
    EXPECT_THROW(validate_cell(UnitCell(20.0, -1.0, 30.0, 90.0, 90.0, 90.0)), CellError);
    EXPECT_THROW(validate_cell(UnitCell(20.0, 25.0, 0.0, 90.0, 90.0, 90.0)), CellError);
}

TEST(CellValidationTest, RejectsNonFiniteLengths) {
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    const double inf_value = std::numeric_limits<double>::infinity();
    EXPECT_THROW(validate_cell(UnitCell(nan_value, 25.0, 30.0, 90.0, 90.0, 90.0)), CellError);
    EXPECT_THROW(validate_cell(UnitCell(20.0, inf_value, 30.0, 90.0, 90.0, 90.0)), CellError);
}

TEST(CellValidationTest, RejectsAnglesOutsideTheOpenInterval) {
    EXPECT_THROW(validate_cell(UnitCell(20.0, 25.0, 30.0, 0.0, 90.0, 90.0)), CellError);
    EXPECT_THROW(validate_cell(UnitCell(20.0, 25.0, 30.0, 180.0, 90.0, 90.0)), CellError);
    EXPECT_THROW(validate_cell(UnitCell(20.0, 25.0, 30.0, -10.0, 90.0, 90.0)), CellError);
    // cos(200) == cos(160), so the radicand test alone would let this through.
    EXPECT_THROW(validate_cell(UnitCell(20.0, 25.0, 30.0, 200.0, 90.0, 90.0)), CellError);
}

TEST(CellValidationTest, RejectsAngleTriplesWithNoRealLattice) {
    // Each angle is individually in range, but no cell has this geometry.
    EXPECT_THROW(validate_cell(UnitCell(10.0, 10.0, 10.0, 150.0, 150.0, 150.0)), CellError);
    EXPECT_THROW(validate_cell(UnitCell(10.0, 10.0, 10.0, 20.0, 20.0, 150.0)), CellError);
}

TEST(CellValidationTest, ParameterizedConstructorRejectsBadInputImmediately) {
    EXPECT_THROW(UnitCell(0.0, 25.0, 30.0, 90.0, 90.0, 90.0), CellError);
}

TEST(CellValidationTest, DefaultConstructionStillWorks) {
    // A default cell is all zeros and would fail validate_cell. That is why
    // validation lives in a free function called at consumption points rather
    // than unconditionally in every constructor.
    EXPECT_NO_THROW(UnitCell{});
}
```

Add `#include <limits>`.

- [ ] **Step 2: Register and confirm they fail to compile**

Add `test_input_validation.cpp` to `add_executable(maptitude_tests ...)`:

```bash
cmake --build build-debug -j
```

Expected: FAIL — `validate_cell` is not declared.

- [ ] **Step 3: Declare the function**

In `include/maptitude/UnitCell.h`, after the `UnitCell` struct definition, still inside `namespace Maptitude`:

```cpp
/// Validate that a unit cell describes a real lattice.
///
/// Runs three independent checks in order: lengths finite and positive; each
/// angle strictly within (0, 180) degrees; and a positive volume radicand.
/// Neither the angle-range check nor the radicand check subsumes the other --
/// cos(200 deg) == cos(160 deg), so an out-of-range angle can pass the
/// radicand test, while three in-range angles (150, 150, 150) can still
/// describe no real lattice.
///
/// \param cell The cell to check.
/// \throws CellError If any check fails; the message names the specific cause.
void validate_cell(const UnitCell& cell);
```

- [ ] **Step 4: Implement it**

In `src/UnitCell.cpp`, add `#include <cmath>`, `#include <sstream>`, and `#include "maptitude/Error.h"` if not already present. The file's anonymous namespace already defines `PI` and `DEG_TO_RAD` — reuse them.

```cpp
void validate_cell(const UnitCell& cell) {
    const double lengths[3] = {cell.a, cell.b, cell.c};
    const char* length_names[3] = {"a", "b", "c"};
    for (int i = 0; i < 3; ++i) {
        if (!std::isfinite(lengths[i]) || lengths[i] <= 0.0) {
            std::ostringstream message;
            message << "Unit cell length " << length_names[i] << " must be finite and positive (got "
                    << lengths[i] << ")";
            throw CellError(message.str());
        }
    }

    const double angles[3] = {cell.alpha, cell.beta, cell.gamma};
    const char* angle_names[3] = {"alpha", "beta", "gamma"};
    for (int i = 0; i < 3; ++i) {
        if (!std::isfinite(angles[i]) || angles[i] <= 0.0 || angles[i] >= 180.0) {
            std::ostringstream message;
            message << "Unit cell angle " << angle_names[i]
                    << " must be strictly between 0 and 180 degrees (got " << angles[i] << ")";
            throw CellError(message.str());
        }
    }

    const double ca = std::cos(cell.alpha * DEG_TO_RAD);
    const double cb = std::cos(cell.beta * DEG_TO_RAD);
    const double cg = std::cos(cell.gamma * DEG_TO_RAD);
    const double radicand = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg;
    if (radicand <= 0.0) {
        std::ostringstream message;
        message << "Unit cell angles (" << cell.alpha << ", " << cell.beta << ", " << cell.gamma
                << ") describe no real lattice: volume radicand is " << radicand;
        throw CellError(message.str());
    }
}
```

This mirrors the radicand already computed in `UnitCell::Volume()` at `src/UnitCell.cpp:17-22`. Do not refactor `Volume()` to call `validate_cell` — that would change its behavior on cells that currently return `nan`, which is a neutrality violation.

- [ ] **Step 5: Call it from the parameterized constructor**

`src/UnitCell.cpp:13-15` currently has an empty body. Add the call:

```cpp
UnitCell::UnitCell(double a, double b, double c, double alpha, double beta, double gamma)
    : a(a), b(b), c(c), alpha(alpha), beta(beta), gamma(gamma) {
    validate_cell(*this);
}
```

Leave `UnitCell() = default;` alone.

- [ ] **Step 6: Call it from the DensityCalculator constructor**

`src/DensityCalculator.cpp:35-37` also has an empty body. Add:

```cpp
DensityCalculator::DensityCalculator(const UnitCell& cell, const std::vector<SymOp>& symops)
    : pimpl_(std::make_unique<Impl>(cell, symops)) {
    // The members of UnitCell are public and mutable, so a cell can be
    // invalidated after construction. Re-check at the consumption point.
    validate_cell(pimpl_->cell);
}
```

- [ ] **Step 7: Build and run**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R CellValidationTest --output-on-failure
```

Expected: seven tests pass.

- [ ] **Step 8: Confirm neutrality**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: the Phase B baseline count, all green. No pin may move — every pinned cell is valid.

- [ ] **Step 9: Commit**

```bash
git add include/maptitude/UnitCell.h src/UnitCell.cpp src/DensityCalculator.cpp tests/cpp/test_input_validation.cpp tests/cpp/CMakeLists.txt
git commit -m "feat: validate unit-cell geometry at construction and consumption"
```

---

### Task 9: Reject non-orthorhombic cells in DensityCalculator

**Risk tier:** standard — a deliberate capability regression that turns currently-returned numbers into an exception; single call site, but the user-visible contract narrows.

**Files:**
- Modify: `src/DensityCalculator.cpp:35-37`
- Modify: `tests/cpp/test_density_calculator_characterization.cpp` (convert the monoclinic pin)
- Modify: `tests/cpp/generate_pins.cpp` (drop the monoclinic pin)
- Modify: `tests/cpp/pin_values.h` (regenerate)
- Test: `tests/cpp/test_input_validation.cpp`

**Interfaces:**
- Consumes: `Maptitude::CellError` (Task 7), `validate_cell` (Task 8).
- Produces: nothing new. Removes `MaptitudePins::FC_MONOCLINIC_*`.

**Why this is a regression and not a bug fix.** The structure-factor pipeline assumes an orthorhombic lattice in four separate places. `src/DensityCalculator.cpp:73-75` computes

```cpp
s2 = (h * h) / (a * a) + (k * k) / (b * b) + (l * l) / (c * c);
```

and the same orthorhombic-only form appears at `:420-422` (solvent), `:515-517`, and `:549-551` (per-shell scaling). Feed it a monoclinic cell and it returns a number — a *wrong* number, computed as though the cell were orthorhombic. Monoclinic and triclinic cells are perfectly valid crystallographic input, so this is a narrowing of the supported domain, not the rejection of malformed input. Real non-orthorhombic support is Phase 4 work. Until then, an exception beats a plausible wrong answer.

This must be recorded in `CHANGELOG.md` as a capability regression (Task 20).

**Acceptance predicate** (spec Section 4.3), stated as acceptance so the sign cannot be misread:

> Accept only if `fabs(cos(alpha)) < 1e-9` **and** `fabs(cos(beta)) < 1e-9` **and** `fabs(cos(gamma)) < 1e-9`. Throw `CellError` if any is `>= 1e-9`.

The tolerance is on the cosine, not the angle, because that is the quantity the pipeline actually drops. `cos(90°)` is `6.12e-17` in IEEE-754, comfortably inside `1e-9`; an angle of 90.0000001 degrees gives a cosine of about `1.7e-9` and is rejected.

- [ ] **Step 1: Write the failing tests**

Append to `tests/cpp/test_input_validation.cpp`:

```cpp
#include <vector>

#include "maptitude/DensityCalculator.h"
#include "maptitude/SymOp.h"

TEST(OrthorhombicGuardTest, AcceptsOrthorhombicCells) {
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    EXPECT_NO_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0), symops));
    EXPECT_NO_THROW(DensityCalculator(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0), symops));
}

TEST(OrthorhombicGuardTest, RejectsMonoclinicAndTriclinicCells) {
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    EXPECT_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 105.0, 90.0), symops), CellError);
    EXPECT_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 120.0), symops), CellError);
    EXPECT_THROW(DensityCalculator(UnitCell(10.0, 12.0, 14.0, 88.0, 95.0, 101.0), symops), CellError);
}

TEST(OrthorhombicGuardTest, ToleranceIsOnTheCosineNotTheAngle) {
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    // cos(90 deg) is ~6.1e-17 in IEEE-754: well inside the tolerance.
    EXPECT_NO_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0), symops));
    // cos(90.0000001 deg) is ~1.7e-9: outside it.
    EXPECT_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0000001, 90.0, 90.0), symops),
                 CellError);
}

TEST(OrthorhombicGuardTest, CellValidityIsCheckedBeforeTheLatticeType) {
    // A cell that is both invalid and non-orthorhombic should report the
    // geometric failure, which is the more specific diagnosis.
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    try {
        DensityCalculator(UnitCell(20.0, 25.0, 30.0, 150.0, 150.0, 150.0), symops);
        FAIL() << "expected CellError";
    } catch (const CellError& e) {
        EXPECT_NE(std::string(e.what()).find("no real lattice"), std::string::npos)
            << "got: " << e.what();
    }
}
```

Note that the last test's input never reaches the parameterized `UnitCell` constructor without throwing — `UnitCell(…, 150, 150, 150)` throws from Task 8's constructor call before `DensityCalculator` is entered. That is the correct outcome and the test still passes, because the assertion is on the message, not on which frame threw.

- [ ] **Step 2: Run and watch them fail**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R OrthorhombicGuardTest --output-on-failure
```

Expected: `RejectsMonoclinicAndTriclinicCells` and `ToleranceIsOnTheCosineNotTheAngle` FAIL (no throw).

- [ ] **Step 3: Add the guard**

In `src/DensityCalculator.cpp`, extend the constructor body from Task 8:

```cpp
DensityCalculator::DensityCalculator(const UnitCell& cell, const std::vector<SymOp>& symops)
    : pimpl_(std::make_unique<Impl>(cell, symops)) {
    validate_cell(pimpl_->cell);
    RequireOrthorhombic(pimpl_->cell);
}
```

and add the helper to the file's anonymous namespace, above the constructor:

```cpp
/// The structure-factor pipeline computes 1/d^2 as
/// (h/a)^2 + (k/b)^2 + (l/c)^2 in four places, which is only correct for an
/// orthorhombic lattice. Non-orthorhombic cells would return a plausible wrong
/// answer; reject them until general lattice support lands.
void RequireOrthorhombic(const UnitCell& cell) {
    constexpr double COSINE_TOLERANCE = 1e-9;
    const double cosines[3] = {std::cos(cell.alpha * DEG_TO_RAD), std::cos(cell.beta * DEG_TO_RAD),
                               std::cos(cell.gamma * DEG_TO_RAD)};
    const char* names[3] = {"alpha", "beta", "gamma"};
    for (int i = 0; i < 3; ++i) {
        if (std::fabs(cosines[i]) >= COSINE_TOLERANCE) {
            std::ostringstream message;
            message << "DensityCalculator supports orthorhombic cells only; angle " << names[i]
                    << " is " << (i == 0 ? cell.alpha : (i == 1 ? cell.beta : cell.gamma))
                    << " degrees";
            throw CellError(message.str());
        }
    }
}
```

`src/DensityCalculator.cpp` may not already define `DEG_TO_RAD`. Check its anonymous namespace; if absent, add `constexpr double DEG_TO_RAD = 3.14159265358979323846 / 180.0;` there rather than reaching into `UnitCell.cpp`'s. Add `#include <sstream>` and `#include <cmath>` if needed.

- [ ] **Step 4: Verify the guard fires**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R OrthorhombicGuardTest --output-on-failure
```

Expected: four tests pass.

- [ ] **Step 5: Convert the monoclinic pin to a rejection test**

The full suite now fails at `DensityCalculatorCharacterizationTest.MonoclinicProducesNumbersToday` — which is exactly what Task 5 built it to do. Replace that test's body in `tests/cpp/test_density_calculator_characterization.cpp`:

```cpp
// Was a pin. Phase 1 narrows the supported domain: a monoclinic cell now
// raises rather than returning a value computed as though it were
// orthorhombic. Recorded in CHANGELOG.md as a capability regression.
TEST(DensityCalculatorCharacterizationTest, MonoclinicIsRejected) {
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    EXPECT_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 105.0, 90.0), symops), CellError);
}
```

Add `#include "maptitude/Error.h"` to that file.

- [ ] **Step 6: Drop the monoclinic pin from the generator and regenerate**

Delete the `FC_MONOCLINIC` block from `EmitFcPins()` in `tests/cpp/generate_pins.cpp` — the generator would now throw partway through and emit a truncated header. Then:

```bash
cmake --build build-debug --target maptitude_pin_generator -j
./build-debug/tests/cpp/maptitude_pin_generator > tests/cpp/pin_values.h
grep -c FC_MONOCLINIC tests/cpp/pin_values.h
```

Expected: `0`.

Regenerating here is legitimate **only** because the change is a documented Section 1.2 exception and this is the one pin it affects. Confirm nothing else moved:

```bash
git diff tests/cpp/pin_values.h
```

Expected: only the four `FC_MONOCLINIC_*` lines removed. **If any other value changed, stop** — an unintended behavior change slipped in and must be found before continuing.

- [ ] **Step 7: Full suite**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: all green. Test count rises by the four new `OrthorhombicGuardTest` cases.

- [ ] **Step 8: Commit**

```bash
git add src/DensityCalculator.cpp tests/cpp/test_input_validation.cpp tests/cpp/test_density_calculator_characterization.cpp tests/cpp/generate_pins.cpp tests/cpp/pin_values.h
git commit -m "feat: reject non-orthorhombic cells rather than returning wrong densities"
```

---

### Task 10: QScoreOptions setter validation

**Risk tier:** standard — header-only setters gain throws; one of the four current failure modes is a non-terminating loop, so the fix converts a hang into an exception.

**Files:**
- Modify: `include/maptitude/QScoreOptions.h:31-50`
- Test: `tests/cpp/test_input_validation.cpp`

**Interfaces:**
- Consumes: nothing from earlier tasks. These setters throw `std::invalid_argument`, **not** a Maptitude exception type. Rationale: they are option-value errors, not structure, grid, symmetry, or cell errors, and the spec does not introduce a fifth Maptitude type for them. `std::invalid_argument` is already caught by the `%exception` block's `const std::exception&` arm and surfaces in Python as `RuntimeError`.
- Produces: nothing consumed by later tasks.

**The four fields** (`include/maptitude/QScoreOptions.h:53-59`) and their current failure modes:

| Field | Accessor | Required | Current failure mode if violated |
| --- | --- | --- | --- |
| `sigma_` (0.6) | `GetSigma` | `> 0` | Division by zero or `nan` in the reference Gaussian |
| `d_rad_` (0.5) | `GetRadialStep` | `> 0` | **Non-terminating loop** — the radial sweep never advances |
| `to_rad_` (2.0) | `GetMaxRadius` | `> 0` | Empty sample set; `nan` score |
| `num_points_` (8) | `GetNumPoints` | `>= 1` | Empty shell; division by zero |

The radial-step case is the reason this task is not cosmetic: a non-positive step hangs the process rather than returning a wrong answer, and a hang in a scoring loop is indistinguishable from a large job.

- [ ] **Step 1: Write the failing tests**

Append to `tests/cpp/test_input_validation.cpp`:

```cpp
#include <stdexcept>

#include "maptitude/QScoreOptions.h"

TEST(QScoreOptionsValidationTest, AcceptsTheDefaults) {
    QScoreOptions options;
    EXPECT_GT(options.GetSigma(), 0.0);
    EXPECT_GT(options.GetRadialStep(), 0.0);
    EXPECT_GT(options.GetMaxRadius(), 0.0);
    EXPECT_GE(options.GetNumPoints(), 1u);
}

TEST(QScoreOptionsValidationTest, RejectsNonPositiveSigma) {
    QScoreOptions options;
    EXPECT_THROW(options.SetSigma(0.0), std::invalid_argument);
    EXPECT_THROW(options.SetSigma(-0.5), std::invalid_argument);
    EXPECT_NO_THROW(options.SetSigma(0.8));
    EXPECT_DOUBLE_EQ(options.GetSigma(), 0.8);
}

TEST(QScoreOptionsValidationTest, RejectsNonPositiveRadialStep) {
    // A non-positive step makes the radial sweep never advance: the process
    // hangs rather than returning a wrong number.
    QScoreOptions options;
    EXPECT_THROW(options.SetRadialStep(0.0), std::invalid_argument);
    EXPECT_THROW(options.SetRadialStep(-0.1), std::invalid_argument);
    EXPECT_NO_THROW(options.SetRadialStep(0.25));
}

TEST(QScoreOptionsValidationTest, RejectsNonPositiveMaxRadius) {
    QScoreOptions options;
    EXPECT_THROW(options.SetMaxRadius(0.0), std::invalid_argument);
    EXPECT_THROW(options.SetMaxRadius(-2.0), std::invalid_argument);
    EXPECT_NO_THROW(options.SetMaxRadius(3.0));
}

TEST(QScoreOptionsValidationTest, RejectsZeroSamplePoints) {
    QScoreOptions options;
    EXPECT_THROW(options.SetNumPoints(0), std::invalid_argument);
    EXPECT_NO_THROW(options.SetNumPoints(1));
    EXPECT_NO_THROW(options.SetNumPoints(16));
}

TEST(QScoreOptionsValidationTest, RejectsNonFiniteValues) {
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    QScoreOptions options;
    EXPECT_THROW(options.SetSigma(nan_value), std::invalid_argument);
    EXPECT_THROW(options.SetRadialStep(nan_value), std::invalid_argument);
    EXPECT_THROW(options.SetMaxRadius(nan_value), std::invalid_argument);
}
```

Check the exact parameter type of `SetNumPoints` in the header — if it takes `unsigned int`, `SetNumPoints(0)` is the only invalid input and negative values are unrepresentable.

- [ ] **Step 2: Run and watch them fail**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R QScoreOptionsValidationTest --output-on-failure
```

Expected: the five rejection tests FAIL (no throw); `AcceptsTheDefaults` passes.

- [ ] **Step 3: Add the validation**

`include/maptitude/QScoreOptions.h` is header-only with inline setters at `:31-50`. Add `#include <cmath>`, `#include <sstream>`, and `#include <stdexcept>` at the top, then a file-local helper above the class:

```cpp
namespace detail {
/// Reject a non-finite or non-positive option value with a message naming the
/// setter, so the caller can find it without a debugger.
inline void RequirePositiveFinite(const char* what, double value) {
    if (!std::isfinite(value) || value <= 0.0) {
        std::ostringstream message;
        message << "QScoreOptions::" << what << " requires a finite positive value (got " << value
                << ")";
        throw std::invalid_argument(message.str());
    }
}
}  // namespace detail
```

Then guard each setter, preserving its existing signature and return type exactly:

```cpp
void SetSigma(double sigma) {
    detail::RequirePositiveFinite("SetSigma", sigma);
    sigma_ = sigma;
}

void SetRadialStep(double d_rad) {
    // A non-positive step makes the radial sweep non-terminating.
    detail::RequirePositiveFinite("SetRadialStep", d_rad);
    d_rad_ = d_rad;
}

void SetMaxRadius(double to_rad) {
    detail::RequirePositiveFinite("SetMaxRadius", to_rad);
    to_rad_ = to_rad;
}

void SetNumPoints(unsigned int num_points) {
    if (num_points < 1) {
        // num_points is unsigned, so zero is the only reachable bad value; name
        // it anyway, per the "errors carry their values" rule in spec 5.3.
        throw std::invalid_argument("QScoreOptions::SetNumPoints requires at least one point, got " +
                                    std::to_string(num_points));
    }
    num_points_ = num_points;
}
```

Match the real parameter names and types from the header — do not change a signature. Leave `SetNormalizeMap`, `SetIsolatePoints`, and `SetRadialSampling` untouched; they take booleans and an enum and have no invalid values.

Do **not** add validation to the constructor or to the member initializers. The defaults are all valid, and a throwing default constructor would break `QScoreOptions options;` everywhere.

- [ ] **Step 4: Build and run**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R QScoreOptionsValidationTest --output-on-failure
```

Expected: six tests pass.

- [ ] **Step 5: Confirm neutrality**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: baseline plus the new tests, all green. The Q-score pins use valid options and must not move.

- [ ] **Step 6: Check the Python side still works**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -c "import maptitude; o = maptitude.QScoreOptions(); o.SetSigma(0.8); print(o.GetSigma())"
.venv/bin/python -c "
import maptitude
try:
    maptitude.QScoreOptions().SetSigma(0.0)
except RuntimeError as exc:
    print('raised:', exc)
"
```

Expected: `0.8`, then a `raised: ...` line. `std::invalid_argument` reaches Python through the `%exception` block's `const std::exception&` arm as `RuntimeError`.

- [ ] **Step 7: Commit**

```bash
git add include/maptitude/QScoreOptions.h tests/cpp/test_input_validation.cpp
git commit -m "feat: reject invalid QScoreOptions values instead of hanging or returning nan"
```

---

### Task 11: SymOp parser undefined behavior and coefficient range

**Risk tier:** standard — fixes genuine UB on non-ASCII input in a parser reachable from user data; the coefficient restriction narrows what the parser accepts.

**Files:**
- Modify: `src/SymOp.cpp:14-65`
- Test: `tests/cpp/test_symop.cpp` (extend the existing file)

**Interfaces:**
- Consumes: `Maptitude::SymOpError` (already exists).
- Produces: nothing new.

**Two defects in `ParseComponent`.**

1. **Undefined behavior.** `src/SymOp.cpp:45` calls `std::isdigit(ch)` where `ch` is a `char`. The `<cctype>` functions are only defined for arguments representable as `unsigned char` or equal to `EOF`. On a platform with signed `char`, any byte above 0x7F — a UTF-8 continuation byte, a Latin-1 accented letter — becomes a negative `int` and indexes the classification table out of bounds. Fix: `std::isdigit(static_cast<unsigned char>(ch))`.

2. **Unrestricted rotation coefficients.** The `+`/`-`/`x`/`y`/`z` handling sets `R[row * 3 + n] = sign` with no check that the position is unset. `"x+x,y,z"` silently parses to a coefficient of 1 (the second `x` overwrites the first rather than summing), and `"x-x,y,z"` yields 0 — neither is a crystallographic symmetry operation, and neither is reported. Crystallographic rotation matrices over the standard setting have entries in `{-1, 0, +1}` with at most one non-zero per row. Reject a repeated axis within a component.

   Restricting the coefficients to `{-1, 0, +1}` also closes a round-trip defect that spec Section 4.3 calls out: `SymOp::ToString` can only emit `x`, `-x`, and so on, so it produces malformed output for any coefficient the parser accepted but the serializer cannot represent. Making the parser reject what the serializer cannot write removes the asymmetry — every operator that parses now round-trips through `ToString` and back to an equal operator. Step 1 adds a test for exactly that property.

- [ ] **Step 1: Write the failing tests**

Append to `tests/cpp/test_symop.cpp` (match the file's existing `TEST(SymOpTest, ...)` naming):

```cpp
TEST(SymOpTest, RejectsHighByteCharactersWithoutUndefinedBehavior) {
    // std::isdigit on a negative char is UB. These inputs must produce a clean
    // SymOpError, not a crash or a garbage parse.
    EXPECT_THROW(SymOp::Parse("\xc3\xa9,y,z"), SymOpError);
    EXPECT_THROW(SymOp::Parse("x,\xff,z"), SymOpError);
    EXPECT_THROW(SymOp::Parse("x,y,\x80"), SymOpError);
}

TEST(SymOpTest, RejectsRepeatedAxisInOneComponent) {
    EXPECT_THROW(SymOp::Parse("x+x,y,z"), SymOpError);
    EXPECT_THROW(SymOp::Parse("x-x,y,z"), SymOpError);
    EXPECT_THROW(SymOp::Parse("x,y+y,z"), SymOpError);
}

TEST(SymOpTest, StillAcceptsRealSymmetryOperators) {
    EXPECT_NO_THROW(SymOp::Parse("x,y,z"));
    EXPECT_NO_THROW(SymOp::Parse("-x,-y,z"));
    EXPECT_NO_THROW(SymOp::Parse("-x,y+1/2,-z+1/2"));
    EXPECT_NO_THROW(SymOp::Parse("y,x,-z"));
    EXPECT_NO_THROW(SymOp::Parse("1/2-x,1/2+y,-z"));
}

TEST(SymOpTest, EveryAcceptedOperatorRoundTripsThroughToString) {
    // ToString can only emit coefficients in {-1, 0, +1}. Once the parser
    // rejects anything it cannot serialize, parse -> ToString -> parse is
    // stable for every accepted input.
    const char* operators[] = {"x,y,z", "-x,-y,z", "y,x,-z", "-x,y+1/2,-z+1/2",
                               "1/2-x,1/2+y,-z"};
    for (const char* text : operators) {
        SymOp first = SymOp::Parse(text);
        SymOp second = SymOp::Parse(first.ToString());
        EXPECT_EQ(first.ToString(), second.ToString()) << "input: " << text;

        auto a = first.Apply(0.3, 0.4, 0.5);
        auto b = second.Apply(0.3, 0.4, 0.5);
        EXPECT_NEAR(a[0], b[0], 1e-12) << "input: " << text;
        EXPECT_NEAR(a[1], b[1], 1e-12) << "input: " << text;
        EXPECT_NEAR(a[2], b[2], 1e-12) << "input: " << text;
    }
}
```

`Apply` has the signature `[[nodiscard]] std::array<double, 3> Apply(double u, double v, double w) const` (`include/maptitude/SymOp.h:75`) — it returns the transformed coordinates rather than writing out-parameters. `ToString` is `[[nodiscard]] std::string ToString() const` at `:81`. Do not add an identity-application test: `TEST(SymOpTest, ApplyIdentity)` already exists at `tests/cpp/test_symop.cpp:54`.

- [ ] **Step 2: Run and watch them fail**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R SymOpTest --output-on-failure
```

Expected: `RejectsHighByteCharactersWithoutUndefinedBehavior` may pass by accident (UB is not required to misbehave) and `RejectsRepeatedAxisInOneComponent` FAILs. Both fixes go in regardless — a test passing by luck under UB is not coverage. `EveryAcceptedOperatorRoundTripsThroughToString` should pass immediately: its inputs already have coefficients in `{-1, 0, +1}`. It is a regression guard that the parser and serializer stay in agreement, not a failing test driving the fix.

- [ ] **Step 3: Fix the `isdigit` call**

In `src/SymOp.cpp:45`, change:

```cpp
} else if (std::isdigit(ch) || ch == '.') {
```

to:

```cpp
// The <cctype> classifiers are only defined for values representable as
// unsigned char; a negative char is undefined behavior.
} else if (std::isdigit(static_cast<unsigned char>(ch)) || ch == '.') {
```

Scan the rest of the file for any other `<cctype>` call on a raw `char` and apply the same cast.

- [ ] **Step 4: Reject repeated axes**

In `ParseComponent`, track which axes the component has already consumed. Add near the top of the function:

```cpp
bool axis_seen[3] = {false, false, false};
```

and in the branch that handles `x`, `y`, and `z` — where it currently does `R[row * 3 + n] = sign;` — guard it:

```cpp
if (axis_seen[n]) {
    throw SymOpError("Axis '" + std::string(1, ch) +
                     "' appears more than once in symmetry operator component: " + component);
}
axis_seen[n] = true;
R[row * 3 + n] = sign;
```

`n` is the existing index the function computes from the axis character (0 for `x`, 1 for `y`, 2 for `z`); use whatever the code already calls it rather than introducing a new variable.

This restricts each row to at most one non-zero entry, each in `{-1, +1}`, which is what a crystallographic symmetry operator in the standard setting has. Do not add a check that every row has exactly one non-zero: a component like `"1/2"` (pure translation, all-zero row) is unusual but is not what this task is scoped to reject.

- [ ] **Step 5: Build and run**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R SymOpTest --output-on-failure
```

Expected: all pass, including the pre-existing `test_symop.cpp` tests.

- [ ] **Step 6: Confirm neutrality**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: baseline plus the new tests. The pins use `"x,y,z"`, which is unaffected.

- [ ] **Step 7: Commit**

```bash
git add src/SymOp.cpp tests/cpp/test_symop.cpp
git commit -m "fix: remove isdigit UB and reject repeated axes in symmetry operators"
```

---

### Task 12: Grid geometry checks and the empty-atom-set contract

**Risk tier:** standard — replaces a hand-rolled partial check with an OpenEye API that is strictly stricter, and disambiguates a nullptr return; both are documented Section 1.2 exceptions.

**Files:**
- Modify: `src/GridOps.cpp:20-60` (`combine_maps`), `:62-81` (`diff_to_calc`), `:84-198` (`wrap_and_pad_grid`)
- Modify: `swig/maptitude.i` (the `wrap_and_pad_grid` Python wrapper ending at `:1041`)
- Test: `tests/cpp/test_grid_ops.cpp` (extend)

**Interfaces:**
- Consumes: `Maptitude::GridError`, `Maptitude::StructureError` (both already exist).
- Produces: `wrap_and_pad_grid` returns `nullptr` **only** to mean "no padding was needed"; the empty-atom-set case now throws `StructureError`.

**Three changes.**

1. **`combine_maps` is origin-blind.** `src/GridOps.cpp:20-60` compares only dimensions and spacing:

   ```cpp
   if (lhs.GetXDim() != rhs.GetXDim() || lhs.GetYDim() != rhs.GetYDim() || lhs.GetZDim() != rhs.GetZDim()) {
       throw GridError("Grid dimensions must match for combination");
   }
   if (std::abs(lhs.GetSpacing() - rhs.GetSpacing()) > 1e-6) {
       throw GridError("Grid spacings must match for combination");
   }
   ```

   Two grids of identical shape and spacing but different origins pass, and the operation combines element `i` of one with element `i` of the other — silently adding densities from different points in space. OpenEye already has the right predicate. `OEGridSameGeometry` (verified at `include/oesystem/api/oesystem/grid_util.h:111-125`) compares `XDim`/`YDim`/`ZDim`, `XMid`/`YMid`/`ZMid`, and `Spacing`.

2. **`diff_to_calc` checks even less** — dimensions only, no spacing check at all (`src/GridOps.cpp:62-81`).

3. **`wrap_and_pad_grid` returns `nullptr` for two unrelated reasons:** `:102` `if (n == 0) return nullptr;` (no heavy atoms found) and `:163` `if (!needs_pad) return nullptr;` (padding unnecessary). The Python wrapper at `swig/maptitude.i:1041` maps both to "return the original grid unchanged" — so passing a molecule with no heavy atoms silently succeeds. Throw `StructureError` for the empty case; keep `nullptr` meaning "no padding needed".

**Note on `OEGridSameGeometry` strictness.** It compares floats with `!=`, i.e. exact equality — stricter than the current `1e-6` spacing tolerance. Two grids whose spacings differ by `1e-9` are combined today and will throw after this change. That is the documented Section 1.2 exception and it is the right trade: an exact-equality geometry check is what makes element-wise indexing sound.

- [ ] **Step 1: Write the failing tests**

Append to `tests/cpp/test_grid_ops.cpp`, reusing the file's existing `MakeTestGrid()` helper:

```cpp
#include "maptitude/Error.h"

static OESystem::OEScalarGrid MakeShiftedGrid(double shift) {
    double minmax[6] = {shift, shift, shift, 9.0 + shift, 9.0 + shift, 9.0 + shift};
    OESystem::OEScalarGrid grid(minmax, 1.0);
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        grid[i] = 1.0f;
    }
    return grid;
}

TEST(GridOpsTest, CombineRejectsGridsWithDifferentOrigins) {
    // Same dims, same spacing, different origin. Element-wise combination would
    // mix densities from different points in space.
    OESystem::OEScalarGrid a = MakeShiftedGrid(0.0);
    OESystem::OEScalarGrid b = MakeShiftedGrid(5.0);
    EXPECT_THROW(combine_maps(a, b, MapOp::ADD), GridError);
}

TEST(GridOpsTest, CombineStillAcceptsIdenticalGeometry) {
    OESystem::OEScalarGrid a = MakeTestGrid();
    OESystem::OEScalarGrid b = MakeTestGrid();
    EXPECT_NO_THROW({
        std::unique_ptr<OESystem::OEScalarGrid> result(combine_maps(a, b, MapOp::ADD));
        ASSERT_NE(result, nullptr);
    });
}

TEST(GridOpsTest, DiffToCalcRejectsMismatchedGeometry) {
    OESystem::OEScalarGrid obs = MakeShiftedGrid(0.0);
    OESystem::OEScalarGrid diff = MakeShiftedGrid(5.0);
    EXPECT_THROW(diff_to_calc(obs, diff), GridError);
}

TEST(GridOpsTest, WrapAndPadThrowsWhenTheMoleculeHasNoHeavyAtoms) {
    OEChem::OEGraphMol mol;  // empty
    OESystem::OEScalarGrid grid = MakeTestGrid();
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 20.0, 25.0, 30.0), StructureError);
}

TEST(GridOpsTest, WrapAndPadReturnsNullptrOnlyWhenNoPaddingIsNeeded) {
    // A molecule already well inside the grid needs no padding: nullptr means
    // "unchanged", and nothing else.
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* atom = mol.NewAtom(6);
    const double coords[3] = {4.5, 4.5, 4.5};
    mol.SetCoords(atom, coords);

    OESystem::OEScalarGrid grid = MakeTestGrid();
    std::unique_ptr<OESystem::OEScalarGrid> result(
        wrap_and_pad_grid(grid, mol, 20.0, 25.0, 30.0));
    EXPECT_EQ(result, nullptr);
}
```

**The parameter order is grid-first, and there is no `UnitCell` overload.** The
live declaration at `include/maptitude/GridOps.h:94-98` is:

```cpp
OESystem::OEScalarGrid* wrap_and_pad_grid(
    const OESystem::OEScalarGrid& grid,
    OEChem::OEMolBase& mol,
    double cell_a, double cell_b, double cell_c,
    double padding = 3.0);
```

Cell edges are passed as three doubles, not as a `UnitCell`. Do not add an
overload — this task is a robustness fix, and a new public signature is a
behavior change the neutrality budget does not cover. Add
`#include <memory>` and `#include "maptitude/GridOps.h"` at the top of the
test file. `UnitCell.h` is not needed for these two tests.

- [ ] **Step 2: Run and watch them fail**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R GridOpsTest --output-on-failure
```

Expected: the three rejection tests FAIL.

- [ ] **Step 3: Replace the hand-rolled check in `combine_maps`**

Spec Section 5.3 requires that every raise, new and existing, name the offending values inline, and calls out this exact message as the counterexample: `"Grid dimensions must match for combination"` does not say what the dimensions were. Add a file-local formatter near the top of `src/GridOps.cpp`, in the file's anonymous namespace if it has one (PascalCase, matching the file-local helper convention in this codebase):

```cpp
/// Render a grid's geometry for an error message: dimensions, centre, spacing.
static std::string DescribeGeometry(const OESystem::OEScalarGrid& grid) {
    std::ostringstream out;
    out << grid.GetXDim() << "x" << grid.GetYDim() << "x" << grid.GetZDim()
        << " centred at (" << grid.GetXMid() << ", " << grid.GetYMid() << ", "
        << grid.GetZMid() << ") spacing " << grid.GetSpacing();
    return out.str();
}
```

Add `#include <sstream>` and `#include <string>` for it, and `#include <oesystem.h>` if not present (for `OEGridSameGeometry`). Then replace both `if` blocks at `src/GridOps.cpp:22-30` with:

```cpp
// OEGridSameGeometry compares dimensions, midpoints, and spacing. The previous
// hand-rolled check ignored the origin, so grids of the same shape at different
// positions were combined element-wise -- mixing densities from different
// points in space.
if (!OESystem::OEGridSameGeometry(lhs, rhs)) {
    throw GridError("Grids must have identical geometry for combination: left is " +
                    DescribeGeometry(lhs) + ", right is " + DescribeGeometry(rhs));
}
```

Leave the rest of the function, including `auto* result = new OESystem::OEScalarGrid(lhs);`, unchanged.

- [ ] **Step 4: Add the same check to `diff_to_calc`**

Replace the dimension-only check at `src/GridOps.cpp:64-68` with the same `OEGridSameGeometry` guard, reusing `DescribeGeometry` so this message also carries the values:

```cpp
if (!OESystem::OEGridSameGeometry(obs_grid, diff_grid)) {
    throw GridError("Observed and difference grids must have identical geometry: observed is " +
                    DescribeGeometry(obs_grid) + ", difference is " + DescribeGeometry(diff_grid));
}
```

Use whatever the function's real parameter names are. Do not touch the `calc = obs_grid[i] - 2.0f * diff_grid[i]` arithmetic.

- [ ] **Step 5: Throw on the empty atom set**

At `src/GridOps.cpp:102`, replace:

```cpp
if (n == 0) return nullptr;
```

with:

```cpp
if (n == 0) {
    // nullptr from this function means "no padding was needed". An empty heavy
    // atom set is a different condition entirely and must not share that
    // signal -- the Python wrapper maps nullptr to "return the grid unchanged".
    throw StructureError("wrap_and_pad_grid requires at least one heavy atom; the molecule has " +
                         std::to_string(mol.NumAtoms()) + " atom(s), none of them heavy");
}
```

Add `#include "maptitude/Error.h"` and `#include <string>` if they are not already included. `mol` is the molecule parameter's name as of `:84`; use whatever the signature actually calls it.

Leave `if (!needs_pad) return nullptr;` at `:163` exactly as it is — that is the meaning `nullptr` now carries exclusively.

- [ ] **Step 6: Document the contract in the header**

In `include/maptitude/GridOps.h`, update the `wrap_and_pad_grid` doc comment above `:94`:

```cpp
/// \returns A newly allocated padded grid, or nullptr if the molecule already
///          fits and no padding is needed. The caller owns the returned grid.
/// \throws StructureError If the molecule contains no heavy atoms.
```

- [ ] **Step 7: Update the Python wrapper's docstring**

The wrapper at `swig/maptitude.i:1041` does `return result if result is not None else grid`. That logic is now correct and unambiguous — keep it. Update the docstring to say so:

```python
    :returns: A padded grid, or the original grid when no padding is needed.
    :raises StructureError: If the molecule contains no heavy atoms.
```

- [ ] **Step 8: Build and run**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R GridOpsTest --output-on-failure
```

Expected: all pass.

- [ ] **Step 9: Confirm neutrality**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: baseline plus the new tests. No pin uses `combine_maps` or `diff_to_calc`, so nothing should move. **If a pin does move, stop and find out why** — it would mean a metric internally calls one of these functions with mismatched geometry today.

- [ ] **Step 10: Commit**

```bash
git add src/GridOps.cpp include/maptitude/GridOps.h swig/maptitude.i tests/cpp/test_grid_ops.cpp
git commit -m "fix: require identical grid geometry and reject empty atom sets"
```

---

### Task 13: Type-check the atom-mask typemap

**Risk tier:** high — the current code reinterpret-casts an arbitrary Python object's `this` attribute to a C++ pointer with zero validation and dereferences it. Any wrong-typed argument is an immediate segfault or worse.

**Files:**
- Modify: `swig/maptitude.i:105-114` (`_maptitude_extract_swig_ptr`), `:136-180` (checker list), `:373-391` (the two mask typemaps)
- Test: `tests/python/test_mask_typemap.py` (create). Step 5 below gives its full contents. Do **not** add these to Task 7's `tests/python/test_exceptions.py`: that file covers the exception taxonomy, while these cover the cross-runtime pointer typemap, and they need different fixtures.

**Interfaces:**
- Consumes: the `DEFINE_OE_TYPE_CHECKER(TAG, MODULE, CLASS)` macro at `swig/maptitude.i:121-133`, and the `#undef` at `:182` (the new checker must be defined before it).
- Produces: nothing consumed by later tasks. Task 14 edits the same file in a different function.

**Background: why struct punning exists here at all.** OpenEye's Python bindings are built against SWIG runtime v4; maptitude's are v5. The two runtimes cannot exchange type descriptors, so `SWIG_ConvertPtr` cannot unwrap an OpenEye object inside a maptitude wrapper. The workaround (`swig/maptitude.i:100-114`) reads the object's `this` attribute and casts the layout-compatible prefix:

```c
struct _SwigPyObjectCompat {
    PyObject_HEAD
    void *ptr;
};
```

That is legitimate, given the constraint. What is not legitimate is doing it without first confirming the object *is* an OpenEye object of the expected class. The file already has the right mechanism — 25 `PyObject_IsInstance`-based checkers at `:136-180` — and 24 of the typemaps use it.

**The hole.** `swig/maptitude.i:389-391`:

```c
%typemap(typecheck, precedence=10) const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* {
    $1 = ($input == Py_None) ? 1 : 1;  // Accept any object; runtime check in %typemap(in)
}
```

The comment promises a runtime check. There is none: the `in` typemap at `:373-387` falls straight through to `_maptitude_extract_swig_ptr` for any non-`None` object. `maptitude.rscc(mol, grid, 2.0, mask="hello")` reads the `this` attribute of a `str` (absent, so likely `NULL`) or, worse, of some unrelated SWIG object, and hands the result to C++ as a predicate to call.

**The pattern to copy.** `OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS` at `swig/maptitude.i:277-307` already does this correctly: typecheck accepts `Py_None` → 1, else tries `SWIG_ConvertPtr`, else calls `CHECKER($input)`; the `in` typemap calls the checker before extracting.

- [ ] **Step 1: Write the failing test**

Create `tests/python/test_mask_typemap.py`:

```python
"""The atom-mask argument must be type-checked before it is dereferenced.

The cross-SWIG-runtime workaround reads an object's `this` attribute and casts
it to a C++ pointer. Without a type check first, a wrong-typed mask is a
segfault, not an exception.
"""

from __future__ import annotations

import pytest

import maptitude

oechem = pytest.importorskip("openeye.oechem")
oegrid = pytest.importorskip("openeye.oegrid")


@pytest.fixture()
def mol_and_grids():
    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, (0.0, 0.0, 0.0))
    obs = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 0.5)
    calc = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 0.5)
    for i in range(obs.GetSize()):
        obs.SetValue(i, 1.0)
        calc.SetValue(i, 1.0)
    return mol, obs, calc


@pytest.mark.parametrize("bad_mask", ["not a predicate", 42, [1, 2, 3], {"a": 1}, object()])
def test_wrong_typed_builtin_mask_raises_rather_than_crashing(mol_and_grids, bad_mask) -> None:
    """Objects with no `this` attribute. These are the easy half."""
    mol, obs, calc = mol_and_grids
    with pytest.raises(TypeError):
        maptitude.rscc(mol, obs, 2.0, bad_mask, calc)


@pytest.mark.parametrize(
    "factory",
    [
        pytest.param(lambda: oechem.OEGraphMol(), id="OEGraphMol"),
        pytest.param(
            lambda: oegrid.OEScalarGrid(
                oechem.OEDoubleArray([-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]), 1.0
            ),
            id="OEScalarGrid",
        ),
        pytest.param(lambda: oechem.OEFloatArray([0.0, 0.0, 0.0]), id="OEFloatArray"),
        pytest.param(lambda: oechem.OEIsHeavy, id="OEIsHeavy-class-not-instance"),
    ],
)
def test_wrong_typed_swig_mask_raises_rather_than_crashing(mol_and_grids, factory) -> None:
    """The dangerous half: real SWIG proxies that DO have a `this` attribute.

    A builtin fails safely by accident — `_maptitude_extract_swig_ptr` finds no
    `this` attribute and returns NULL before it can pun anything. These objects
    have one, so the extractor happily reinterpret_casts an unrelated OpenEye
    C++ object to a predicate pointer. This is the case the isinstance check in
    the typemap exists to stop, and the only case that distinguishes the fixed
    build from the broken one.
    """
    mol, obs, calc = mol_and_grids
    with pytest.raises(TypeError):
        maptitude.rscc(mol, obs, 2.0, factory(), calc)


def test_none_mask_is_still_accepted(mol_and_grids) -> None:
    mol, obs, calc = mol_and_grids
    result = maptitude.rscc(mol, obs, 2.0, None, calc)
    assert result is not None


def test_a_real_predicate_is_still_accepted(mol_and_grids) -> None:
    mol, obs, calc = mol_and_grids
    mask = oechem.OEIsHeavy()
    result = maptitude.rscc(mol, obs, 2.0, mask, calc)
    assert result is not None
```

`oechem.OEIsHeavy` is a confirmed `OEUnaryAtomPred` subclass (spec Section 4.1.1 records the verified MRO), so it must still be accepted after the fix. If you want broader coverage, `oechem.OEAndAtom(...)`, `oechem.OENotAtom(...)`, `oechem.OEHasResidueNumber(...)`, and `oechem.OEIsBackboneAtom()` were verified alongside it and can be added as parametrized positive cases.

- [ ] **Step 2: Run it — expect a crash, not a failure**

```bash
.venv/bin/python -m pytest tests/python/test_mask_typemap.py -v
```

Expected: `test_wrong_typed_swig_mask_raises_rather_than_crashing` **segfaults
or aborts** the pytest process rather than failing cleanly. That is the defect.

`test_wrong_typed_builtin_mask_raises_rather_than_crashing` will most likely
pass even before the fix, because those objects have no `this` attribute and
`_maptitude_extract_swig_ptr` returns NULL. Do not read that as evidence the
bug is absent — it is the SWIG-proxy case that discriminates. If the proxy case
also happens to raise rather than crash, record exactly what it raised; the fix
is unchanged either way, but the honest claim afterwards is "raises `TypeError`
deterministically" rather than "no longer crashes".

Run it in a subprocess so a crash does not obscure the rest:

```bash
.venv/bin/python -m pytest tests/python/test_mask_typemap.py -v -p no:cacheprovider || echo "exit status $?"
```

- [ ] **Step 3: Define the checker for the predicate type**

In `swig/maptitude.i`, add to the checker list at `:136-180` — **before** the `#undef DEFINE_OE_TYPE_CHECKER` at `:182`:

```c
DEFINE_OE_TYPE_CHECKER(oeunaryatompred, "openeye.oechem", "OEUnaryAtomPred")
```

The class name is not a guess. Spec Section 4.1.1 records the verification: `OEUnaryAtomPred` is the Python base of `OESystem::OEUnaryPredicate<OEChem::OEAtomBase>`, with the full MRO `OEIsHeavy -> OEUnaryAtomPred -> OEUnaryAtomBoolFunc -> object`. `OEIsHeavy`, `OEAndAtom`, `OENotAtom`, `OEHasResidueNumber`, and `OEIsBackboneAtom` were each confirmed to satisfy `isinstance(o, oechem.OEUnaryAtomPred)`, so simple, composed, and negated predicates all continue to work.

Checking against `OEUnaryAtomPred` rather than a leaf class is what makes user-defined predicate subclasses pass too — a Python class deriving from `OEUnaryAtomPred` is an instance of it.

The macro at `:121-133` generates the function `_maptitude_is_oeunaryatompred` from this `TAG` (the body is `static bool _maptitude_is_##TAG(PyObject* obj)`). Steps 5 and 6 call that name.

- [ ] **Step 4: Harden the extractor**

`_maptitude_extract_swig_ptr` at `swig/maptitude.i:105-114` should never return a pointer it did not actually read. Add a null guard so a missing `this` attribute yields `NULL` rather than a garbage cast. The comment is required, not decorative — spec Section 4.1.2 mandates it:

```c
/* Defense in depth, NOT a fix. Struct punning across two SWIG runtimes cannot
   be made safe, only unreachable from bad input: this function still casts an
   arbitrary object's `this` attribute to _SwigPyObjectCompat and reads through
   it, and no guard here can validate that layout. The isinstance checkers in
   the typemaps are the actual defense. Do not relax a typemap's type check on
   the belief that this function is hardened -- it is not. */
static void* _maptitude_extract_swig_ptr(PyObject* obj) {
    if (obj == NULL || obj == Py_None) {
        return NULL;
    }
    PyObject* this_attr = PyObject_GetAttrString(obj, "this");
    if (this_attr == NULL) {
        PyErr_Clear();
        return NULL;
    }
    void* ptr = ((_SwigPyObjectCompat*)this_attr)->ptr;
    Py_DECREF(this_attr);
    return ptr;
}
```

Preserve whatever refcount handling the existing function already does — read it first and change only the guards. The struct punning stays; it is the type check in front of it that was missing.

- [ ] **Step 5: Fix the typecheck typemap**

Replace `swig/maptitude.i:389-391` with the pattern from `OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS` at `:277-307`:

```c
%typemap(typecheck, precedence=10) const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* {
    if ($input == Py_None) {
        $1 = 1;
    } else {
        void* argp = 0;
        if (SWIG_IsOK(SWIG_ConvertPtr($input, &argp, $descriptor, 0))) {
            $1 = 1;
        } else {
            $1 = _maptitude_is_oeunaryatompred($input);
        }
    }
}
```

`_maptitude_is_oeunaryatompred` is the name the macro generates from the `TAG` argument `oeunaryatompred`; the macro body at `:121-133` declares `static bool _maptitude_is_##TAG(PyObject* obj)`.

- [ ] **Step 6: Fix the `in` typemap**

Replace `swig/maptitude.i:373-387` so it validates before extracting:

```c
%typemap(in) const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* {
    if ($input == Py_None) {
        $1 = NULL;
    } else {
        void* argp = 0;
        if (SWIG_IsOK(SWIG_ConvertPtr($input, &argp, $descriptor, 0))) {
            $1 = reinterpret_cast<$1_ltype>(argp);
        } else if (_maptitude_is_oeunaryatompred($input)) {
            /* Cross-runtime: OpenEye is built against SWIG 4, this module
               against SWIG 5, so their type descriptors are incompatible and
               SWIG_ConvertPtr cannot unwrap the object. Punning the layout-
               compatible prefix is safe only because the isinstance check
               above already established the object's type. */
            $1 = reinterpret_cast<$1_ltype>(_maptitude_extract_swig_ptr($input));
            if ($1 == NULL) {
                SWIG_exception_fail(SWIG_TypeError,
                                    "could not extract the underlying OEUnaryPredicate pointer");
            }
        } else {
            SWIG_exception_fail(SWIG_TypeError,
                                "argument must be an OEUnaryPredicate<OEAtomBase> or None");
        }
    }
}
```

Keep the existing typemap's `$1_ltype` / `$descriptor` usage if it differs — those are SWIG-version-sensitive.

- [ ] **Step 7: Rebuild and run**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -m pytest tests/python/test_mask_typemap.py -v
```

Expected: all seven pass. Every bad mask raises `TypeError`; `None` and a real predicate both still work.

- [ ] **Step 8: Confirm neutrality and no other typemap broke**

```bash
.venv/bin/python -m pytest tests/python/ -v
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: everything green. The mask argument defaults to `None` in every pin, so no score moves.

- [ ] **Step 9: Commit**

```bash
git add swig/maptitude.i tests/python/test_mask_typemap.py
git commit -m "fix: type-check the atom mask before casting it across SWIG runtimes"
```

---

### Task 14: Remove the cross-allocator double free in the grid wrapper

**Risk tier:** high — the current code `delete`s a pointer allocated by a different runtime's allocator and then overwrites the owning object's pointer field. It is a heap corruption bug that may not reproduce deterministically.

**Files:**
- Modify: `swig/maptitude.i:185-218` (`_maptitude_wrap_as_oe_grid`)
- Test: `tests/python/test_grid_wrapper.py` (create)

**Interfaces:**
- Consumes: the checker infrastructure at `swig/maptitude.i:121-180`.
- Produces: nothing consumed by later tasks.

**The bug.** `swig/maptitude.i:213-215`:

```c
_SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
delete reinterpret_cast<OESystem::OEScalarGrid*>(swig_this->ptr);
swig_this->ptr = grid;
```

This constructs a fresh Python `OEScalarGrid` through OpenEye's bindings, then throws away the object OpenEye allocated and points the wrapper at maptitude's object instead. Two things are wrong:

1. **Cross-allocator delete.** The discarded grid was allocated inside OpenEye's shared library, by OpenEye's `operator new`. `delete` here runs maptitude's `operator delete`. On a platform where the two link different C++ runtimes or different heaps — and Windows is exactly that platform — this is heap corruption. It may appear to work for a long time.
2. **Ownership confusion.** After the swap, the Python object's destructor will `delete` maptitude's grid using OpenEye's `operator delete`: the same mismatch in the other direction, plus a second free if maptitude also owns it.

**The fix: copy the data instead of swapping the pointer.** Construct the Python-side grid with the right geometry, then copy element values into it through the public API. Each allocation is freed by the allocator that made it. The cost is one grid-sized copy on a function that is already allocating a grid — negligible next to the FFT pipeline that produced it.

- [ ] **Step 1: Write the test**

Create `tests/python/test_grid_wrapper.py`:

```python
"""Grids returned to Python must be independently owned copies.

The wrapper used to delete OpenEye's allocation and swap in maptitude's
pointer, so the two runtimes freed each other's memory. These tests exercise
the return path hard enough that a heap problem shows up as a crash.
"""

from __future__ import annotations

import gc

import pytest

import maptitude

oechem = pytest.importorskip("openeye.oechem")
oegrid = pytest.importorskip("openeye.oegrid")


def _make_grid(value: float = 1.0):
    grid = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 1.0)
    for i in range(grid.GetSize()):
        grid.SetValue(i, value)
    return grid


def test_combined_grid_has_the_expected_values() -> None:
    a = _make_grid(1.0)
    b = _make_grid(2.0)
    result = maptitude.combine_maps(a, b, maptitude.MapOp.ADD)
    assert result.GetSize() == a.GetSize()
    for i in range(result.GetSize()):
        assert result.GetValue(i) == pytest.approx(3.0)


def test_returned_grid_survives_its_inputs() -> None:
    """The result must not alias memory owned by the arguments."""
    result = maptitude.combine_maps(_make_grid(1.0), _make_grid(2.0), maptitude.MapOp.ADD)
    gc.collect()
    assert result.GetValue(0) == pytest.approx(3.0)


def test_returned_grid_geometry_matches_the_input() -> None:
    a = _make_grid()
    result = maptitude.combine_maps(a, _make_grid(), maptitude.MapOp.ADD)
    assert result.GetXDim() == a.GetXDim()
    assert result.GetYDim() == a.GetYDim()
    assert result.GetZDim() == a.GetZDim()
    assert result.GetSpacing() == pytest.approx(a.GetSpacing())


def test_repeated_allocation_does_not_corrupt_the_heap() -> None:
    """A single mismatched free may not fault; a few hundred usually will."""
    for _ in range(300):
        result = maptitude.combine_maps(_make_grid(1.0), _make_grid(2.0), maptitude.MapOp.ADD)
        assert result.GetValue(0) == pytest.approx(3.0)
        del result
    gc.collect()
```

Check which Python entry points actually route through `_maptitude_wrap_as_oe_grid` — `combine_maps` is the likely one, but grep the `%typemap(out)` directives in `swig/maptitude.i` to confirm and use whichever functions are covered.

- [ ] **Step 2: Run the test against the current build**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -m pytest tests/python/test_grid_wrapper.py -v
```

Expected: probably passes. Heap corruption is not required to manifest. Record the result honestly — "passed before the fix" does not mean there is no bug; it means the test is not a reliable detector. Run it again under a heap checker if one is available:

```bash
MallocScribble=1 MallocPreScribble=1 .venv/bin/python -m pytest tests/python/test_grid_wrapper.py -v
```

On macOS those environment variables make the allocator poison freed memory, which turns a use-after-free into a visible garbage value.

- [ ] **Step 3: Read the function before changing it**

```bash
sed -n '185,218p' swig/maptitude.i
```

The relevant facts, already confirmed:

- The Python object is built with `PyObject_CallNoArgs(grid_cls)`, so it is a
  **default-constructed** `OEScalarGrid` — dimension zero, no geometry.
- The local variable names are `oe_grid` (the Python object) and `thisAttr`
  (its `this` attribute). Use those exact names; do not invent `pyGrid`.
- The last three statements are the unsafe part: they `delete` the grid
  OpenEye allocated, overwrite `swig_this->ptr` with a maptitude-allocated
  pointer, and return.

Because the destination is default-constructed, **an element-by-element copy
loop is wrong** — `dest->GetSize()` is zero, so the loop would write nothing
and a size assertion would fire on every single call, turning every grid
return into a `RuntimeError`. The destination has to acquire the source's
geometry first.

- [ ] **Step 4: Replace the pointer swap with an assignment**

`OEScalarGrid` has a public copy-assignment operator —
`OEScalarGrid &operator=(const OEScalarGrid &rhs);` at `scalargrid.h:45`. It
copies dimensions, spacing, midpoints, title, and all element values in one
call, so there is nothing to reimplement and no geometry precondition to
enforce. Use it. Replace `swig/maptitude.i:213-215` — the three lines from
`_SwigPyObjectCompat* swig_this = ...` through `swig_this->ptr = grid;` —
with:

```c
    /* Copy the value into the Python-side grid rather than swapping pointers.
       The object under `thisAttr` was allocated inside OpenEye's shared
       library; deleting it here would run this module's operator delete on
       another runtime's allocation, and pointing it at our grid would then
       have OpenEye's destructor free our memory. Each allocation must be
       released by the allocator that made it.

       Assignment, not an element loop: `oe_grid` is default-constructed by
       PyObject_CallNoArgs above, so it has no geometry yet. operator= copies
       dimensions, spacing, midpoints, title, and data together. */
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    OESystem::OEScalarGrid* dest =
        reinterpret_cast<OESystem::OEScalarGrid*>(swig_this->ptr);
    if (dest == NULL) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_RuntimeError,
                        "failed to access the wrapped OEScalarGrid");
        return NULL;
    }

    *dest = *grid;

    /* We own `grid`; the Python object owns `dest` and always has. */
    delete grid;
    Py_DECREF(thisAttr);
    return oe_grid;
```

The trailing `Py_DECREF(thisAttr); return oe_grid;` replaces the two lines the
original function ended with — do not leave a duplicate pair below. Every
other refcount and error path in `:185-212` stays exactly as it is.

Verify the assignment actually transferred geometry, not just values — the
test at Step 1 (`test_returned_grid_geometry_matches_the_input`) is what
catches a destination left at dimension zero.

- [ ] **Step 5: Rebuild and run**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -m pytest tests/python/test_grid_wrapper.py -v
```

Expected: all four pass, including the 300-iteration loop.

- [ ] **Step 6: Check for a leak**

The new code allocates and frees on every call. Confirm memory is flat across many iterations:

```bash
.venv/bin/python - <<'EOF'
import resource

import maptitude
from openeye import oechem, oegrid


def make():
    g = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 1.0)
    for i in range(g.GetSize()):
        g.SetValue(i, 1.0)
    return g


for _ in range(200):
    maptitude.combine_maps(make(), make(), maptitude.MapOp.ADD)
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

for _ in range(2000):
    maptitude.combine_maps(make(), make(), maptitude.MapOp.ADD)
after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

print(f"peak rss before={before} after={after} growth={after - before}")
EOF
```

Expected: growth is small and does not scale with the iteration count. A growth roughly proportional to `2000 * grid_bytes` means the `delete grid;` path is being missed on some branch.

- [ ] **Step 7: Confirm neutrality**

```bash
.venv/bin/python -m pytest tests/python/ -v
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: everything green. The copy is exact — `float` to `float`, no conversion — so no value changes.

- [ ] **Step 8: Commit**

```bash
git add swig/maptitude.i tests/python/test_grid_wrapper.py
git commit -m "fix: copy grid values instead of freeing another runtime's allocation"
```

---

### Task 15: FFTW resource safety and planner locking

**Risk tier:** high — nine manual allocations and five plans across 200 lines of a function with throw sites; converts raw resource management to RAII and adds a mutex around a non-thread-safe library API.

**Files:**
- Modify: `src/DensityCalculator.cpp` (Steps 6-10, roughly `:379-590`)
- Test: `tests/cpp/test_density_calculator_characterization.cpp` (already covers this — extend with a throw-path test)

**Interfaces:**
- Consumes: `MaptitudePins::FC_ORTHORHOMBIC_*` (Task 5) — those pins are the only thing that makes this refactor verifiable.
- Produces: nothing consumed by later tasks.

**Two problems.**

1. **Leaks on every throw path.** `Calculate` performs nine `fftw_alloc_complex` calls and creates five plans, freeing each with an explicit `fftw_free` / `fftw_destroy_plan`. Any exception between an allocation and its matching free leaks the buffer. `Calculate` calls into OpenEye and into maptitude code that throws `GridError`, so this is reachable, not theoretical.

2. **The FFTW planner is not thread-safe.** `fftw_plan_dft_3d` and `fftw_destroy_plan` mutate global planner state. `fftw_execute` on an already-created plan **is** thread-safe. Two threads calling `Calculate` concurrently — entirely possible from Python with `concurrent.futures.ThreadPoolExecutor`, since the SWIG wrappers release the GIL for long-running C++ calls — can corrupt the planner. Guard **only** plan creation and destruction.

**Confirmed inventory** (read the file to reconfirm the line numbers before editing; they will have drifted):

| Allocation | Freed at | Notes |
| --- | --- | --- |
| `Fc_3d` (`:379`) | `:441` | |
| `mask_in` (`:401`) | `:410` | |
| `mask_fft` (`:400`) | `:431` | |
| `rho_complex` (`:437`) | `:585` | longest-lived |
| `rho_in` (`:457`) | `:466` | |
| `F_calc` (`:458`) | `:577` | |
| `obs_in` (`:470`) | `:492` | |
| `Fobs_3d` (`:471`) | `:569` | |
| `rho_scaled` (`:572`) | `:582` | |

Five plans: `:406-407`, `:438`, `:463`, `:489`, `:573`. All use `FFTW_ESTIMATE`.

**The memory-profile constraint.** The frees are deliberately interleaved, not batched at the end. `mask_in` is released at `:410`, long before the function returns, so the peak resident set stays well below the sum of all nine buffers. On a large cell each buffer is tens of megabytes; letting every `unique_ptr` live to end-of-scope could multiply peak memory several-fold. **The conversion must call `.reset()` explicitly at each current free point.** RAII here is a safety net for the throw paths, not a licence to defer every free to scope exit.

- [ ] **Step 1: Re-read the current code and confirm the inventory**

```bash
grep -n "fftw_alloc_complex\|fftw_free\|fftw_plan_dft_3d\|fftw_destroy_plan\|fftw_execute" src/DensityCalculator.cpp
```

Expected: nine allocs, nine frees, five plan creations, five destroys, five executes. **If the counts differ from the table above, update the table before editing** — a missed buffer is a leak that survives the refactor.

Now record the memory baseline, before touching `src/DensityCalculator.cpp`.
Step 6 compares post-refactor peak RSS against this number, and there is no way
to recover it afterwards without a second worktree:

```bash
cmake --build build-debug -j
/usr/bin/time -l ./build-debug/tests/cpp/maptitude_tests --gtest_filter='DensityCalculatorCharacterizationTest.*' 2>&1 | grep -i "maximum resident"
```

Write the reported byte count down. On Linux use `/usr/bin/time -v` and read
`Maximum resident set size (kbytes)` instead; the units differ, so compare like
with like in Step 6.

- [ ] **Step 2: Write the throw-path test**

Append to `tests/cpp/test_density_calculator_characterization.cpp`:

```cpp
// Calculate has nine FFTW allocations and five plans. Before the RAII
// conversion, an exception from inside the pipeline leaked every buffer
// allocated up to that point. Repeating a throwing call many times makes a
// leak visible as unbounded growth; the assertion here is only that the
// exception escapes cleanly and the process survives.
TEST(DensityCalculatorCharacterizationTest, ThrowingPathDoesNotDestabilizeTheProcess) {
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
    OESystem::OEScalarGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 6.0, 0.5);

    DensityCalculator calc(cell, symops);
    for (int i = 0; i < 50; ++i) {
        // A non-positive resolution is rejected early; use whichever guarded
        // input reaches furthest into the pipeline before throwing.
        EXPECT_THROW(calc.Calculate(mol, obs, -1.0), GridError);
    }

    // The pipeline must still work afterwards.
    std::unique_ptr<OESystem::OEScalarGrid> fc(calc.Calculate(mol, obs, 2.0));
    ASSERT_NE(fc, nullptr);
    ExpectPinned(Summarize(*fc).sum, MaptitudePins::FC_ORTHORHOMBIC_SUM);
}
```

`resolution <= 0.0` is rejected at `src/DensityCalculator.cpp:223-225`, before any allocation — so this test proves the guard works but exercises no FFTW cleanup. If you can find an input that throws *after* the first `fftw_alloc_complex` (a grid geometry the later steps reject, for instance), prefer it and say so in a comment. If you cannot, keep this test as a regression guard and rely on Step 6's leak measurement for the allocation paths.

- [ ] **Step 3: Add the RAII types and the planner mutex**

In `src/DensityCalculator.cpp`, add `#include <memory>` and `#include <mutex>`, then define these in the file's anonymous namespace, above `Calculate`:

```cpp
/// FFTW buffers come from fftw_malloc, not operator new, so they need their own
/// deleter. RAII here guards the throw paths: Calculate performs nine
/// allocations across ~200 lines and calls into code that can throw.
struct FftwComplexDeleter {
    void operator()(fftw_complex* p) const noexcept {
        if (p != nullptr) {
            fftw_free(p);
        }
    }
};

using FftwComplexPtr = std::unique_ptr<fftw_complex, FftwComplexDeleter>;

/// fftw_plan is a pointer to an opaque fftw_plan_s.
struct FftwPlanDeleter {
    void operator()(fftw_plan_s* p) const noexcept;
};

using FftwPlanPtr = std::unique_ptr<fftw_plan_s, FftwPlanDeleter>;

/// fftw_plan_dft_3d and fftw_destroy_plan mutate global planner state and are
/// not thread-safe. fftw_execute on an already-created plan is, so this guards
/// only creation and destruction. SWIG releases the GIL for long C++ calls, so
/// concurrent Calculate from a Python thread pool is reachable.
std::mutex& FftwPlannerMutex() {
    static std::mutex mutex;
    return mutex;
}

void FftwPlanDeleter::operator()(fftw_plan_s* p) const noexcept {
    if (p != nullptr) {
        std::lock_guard<std::mutex> lock(FftwPlannerMutex());
        fftw_destroy_plan(p);
    }
}

/// Create a plan under the planner lock.
FftwPlanPtr MakePlan3d(int n0, int n1, int n2, fftw_complex* in, fftw_complex* out, int sign,
                       unsigned int flags) {
    std::lock_guard<std::mutex> lock(FftwPlannerMutex());
    return FftwPlanPtr(fftw_plan_dft_3d(n0, n1, n2, in, out, sign, flags));
}
```

`fftw_plan` is a typedef for `fftw_plan_s*`; `std::unique_ptr<fftw_plan_s, FftwPlanDeleter>` therefore holds exactly an `fftw_plan`. Confirm against `<fftw3.h>`; if the typedef differs in this FFTW version, adjust the element type.

- [ ] **Step 4: Convert the allocations one at a time**

Work through the nine allocations in order. For each, apply the same three-part transformation and **build after each one**. Do not convert all nine and then build — a single mistake becomes nine suspects.

The transformation, using `Fc_3d` as the worked example:

```cpp
// Before:
fftw_complex* Fc_3d = fftw_alloc_complex(grid_size);
// ... uses ...
fftw_free(Fc_3d);

// After:
FftwComplexPtr Fc_3d_owner(fftw_alloc_complex(grid_size));
if (!Fc_3d_owner) {
    throw GridError("FFTW allocation failed for the calculated structure factors");
}
fftw_complex* Fc_3d = Fc_3d_owner.get();
// ... uses unchanged ...
Fc_3d_owner.reset();  // release point preserved from the pre-RAII code
```

Do not write the old call into the replacement comment. Step 6 counts the
remaining call sites by grepping the source, and a comment that quotes
`fftw_free(...)` is indistinguishable from an unconverted site.

Three rules:

1. **Keep the raw `fftw_complex*` local.** Every use site downstream stays untouched, so the diff is small and reviewable.
2. **Replace each `fftw_free(x)` with `x_owner.reset()` at the same line.** This is what preserves the peak-memory profile. A buffer freed at `:410` today must be freed at `:410` after the change.
3. **After a `reset()`, the raw pointer is dangling.** Confirm by reading forward that nothing uses it past that point. `grep -n "Fc_3d" src/DensityCalculator.cpp` after each conversion and check every hit is before the reset.

Add the null check on each allocation. `fftw_alloc_complex` returns `NULL` on failure and the current code does not check — a large cell at high resolution can genuinely exhaust memory, and the present behavior is a null dereference.

- [ ] **Step 5: Convert the five plans**

For each plan, replace the creation and destruction:

```cpp
// Before:
fftw_plan plan = fftw_plan_dft_3d(nz, ny, nx, in, out, FFTW_BACKWARD, FFTW_ESTIMATE);
fftw_execute(plan);
fftw_destroy_plan(plan);

// After:
FftwPlanPtr plan = MakePlan3d(nz, ny, nx, in, out, FFTW_BACKWARD, FFTW_ESTIMATE);
if (!plan) {
    throw GridError("FFTW planning failed");
}
fftw_execute(plan.get());
plan.reset();  // destroy point preserved from the pre-RAII code
```

Preserve each call's real argument order and sign — copy them from the existing line; do not retype from memory. `fftw_execute` stays outside the lock: it is thread-safe on a created plan and holding the mutex across it would serialize the whole pipeline and destroy the OpenMP speedup.

Build and run the pins after each plan conversion:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R DensityCalculatorCharacterizationTest --output-on-failure
```

- [ ] **Step 6: Verify no leak and no regression**

Count **call sites**, not textual occurrences. `FftwPlanDeleter`'s doc comment
names `fftw_destroy_plan` in prose, so a bare `grep -c` over the raw file
overcounts. Strip line comments first and require the opening paren:

```bash
sed 's://.*::' src/DensityCalculator.cpp | grep -c "fftw_free("
sed 's://.*::' src/DensityCalculator.cpp | grep -c "fftw_destroy_plan("
```

Expected: each returns exactly `1` — `fftw_free(` inside `FftwComplexDeleter`
and `fftw_destroy_plan(` inside `FftwPlanDeleter::operator()`. Any higher count
is an unconverted site. (The `sed` strips `//` to end of line; this file has no
`//` inside string literals, so nothing legitimate is lost. Confirm with
`grep -n '"[^"]*//' src/DensityCalculator.cpp` returning nothing.)

Then confirm the deleters are the *only* remaining sites by eye:

```bash
grep -n "fftw_free(\|fftw_destroy_plan(" src/DensityCalculator.cpp
```

Expected: two hits, both inside the anonymous-namespace deleters added in Step 3.

Then measure:

```bash
ctest --test-dir build-debug -R DensityCalculatorCharacterizationTest --output-on-failure
/usr/bin/time -l ./build-debug/tests/cpp/maptitude_tests --gtest_filter='DensityCalculatorCharacterizationTest.*' 2>&1 | grep -i "maximum resident"
```

Compare the peak RSS against the baseline you recorded in Step 1. If you skipped
that measurement, you cannot recover it by stashing — the working tree carries
six unrelated uncommitted files that a stash would sweep up. Build the baseline
in a scratch worktree at the pre-task commit instead
(`git worktree add /tmp/maptitude-prefftw <commit>`), measure there, and remove
it afterwards.

Expected: within a few percent. **A large increase means a `reset()` was moved to scope exit** — find it and put it back at the original free point.

- [ ] **Step 7: Verify thread safety**

```cpp
// Add to tests/cpp/test_density_calculator_characterization.cpp
TEST(DensityCalculatorCharacterizationTest, ConcurrentCalculateIsSafe) {
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");

    std::vector<std::thread> threads;
    std::vector<double> sums(4, 0.0);
    for (int t = 0; t < 4; ++t) {
        threads.emplace_back([&, t]() {
            OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
            OESystem::OEScalarGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 6.0, 0.5);
            DensityCalculator calc(cell, symops);
            std::unique_ptr<OESystem::OEScalarGrid> fc(calc.Calculate(mol, obs, 2.0));
            sums[t] = Summarize(*fc).sum;
        });
    }
    for (auto& thread : threads) {
        thread.join();
    }

    for (double sum : sums) {
        ExpectPinned(sum, MaptitudePins::FC_ORTHORHOMBIC_SUM);
    }
}
```

Add `#include <thread>`. Run it repeatedly:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug -R ConcurrentCalculateIsSafe --output-on-failure --repeat until-fail:10
```

Expected: ten consecutive passes, all four threads producing the pinned value. Run once more under ThreadSanitizer if the toolchain supports it:

```bash
cmake -S . -B build-tsan -DCMAKE_BUILD_TYPE=Debug \
  -DOPENEYE_ROOT="${OPENEYE_ROOT}" -DMAPTITUDE_BUILD_PYTHON=OFF \
  -DMAPTITUDE_BUILD_TESTS=ON -DCMAKE_CXX_FLAGS="-fsanitize=thread -g"
cmake --build build-tsan -j
./build-tsan/tests/cpp/maptitude_tests --gtest_filter='*ConcurrentCalculateIsSafe*'
```

TSan may report pre-existing races inside FFTW or OpenEye that are outside this task's scope. Report what it finds; fix only races in maptitude's own code.

- [ ] **Step 8: Full neutrality check**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: all green, every `FC_ORTHORHOMBIC_*` pin unmoved. **This is the single most important pin check in the plan** — the whole point of Task 5 was to make this refactor verifiable.

- [ ] **Step 9: Commit**

```bash
git add src/DensityCalculator.cpp tests/cpp/test_density_calculator_characterization.cpp
git commit -m "fix: manage FFTW buffers and plans with RAII and lock the planner"
```

---

### Task 16: Python wrapper hygiene

**Risk tier:** standard — three small wrapper fixes in `%pythoncode` plus a dead-code removal; one changes an observable default (a documented Section 1.2 exception).

**Files:**
- Modify: `swig/maptitude.i:882-906` (`rscc`), `:909-936` (`rsr`), `:964-980` (`coverage`)
- Modify: `tests/python/test_maptitude.py:205-211` (remove the duplicate `_has_openeye`)
- Test: `tests/python/test_wrapper_hygiene.py` (create)

**Interfaces:**
- Consumes: nothing from earlier tasks.
- Produces: `coverage(obj, grid, sigma=None, mask=None, options=None)` — the
  parameter order is unchanged from the current wrapper; only `sigma`'s default
  moves from `1.0` to `None`.

**Three defects.**

1. **`rscc` and `rsr` mutate the caller's options object.** `swig/maptitude.i:904` and `:934` both do `options.SetAtomRadiusMethod(atom_radius)` on the object the caller passed in. Reusing one `RsccOptions` across calls with different `atom_radius` strings silently leaves it modified. Copy before mutating.

2. **`coverage` uses a sentinel that cannot express the default.** `swig/maptitude.i:964-980`:

   ```python
   if sigma != 1.0:
       options.SetSigma(sigma)
   ```

   Passing `sigma=1.0` explicitly is indistinguishable from not passing it, so an explicit `1.0` never reaches `SetSigma`. Replace with `sigma=None` meaning "leave the options value alone".

   **This moves scores today — it is not a latent bug.** Whenever a caller passes
   both `sigma=1.0` and an `options` object carrying a different sigma, the
   explicit `1.0` is swallowed and the options value silently wins. `coverage`
   thresholds at `mean + sigma * stddev` (`src/Metric.cpp:679-681`), so on any
   grid with nonzero stddev the two sigmas produce different per-atom scores.
   After the fix the explicit argument wins, as the signature has always
   promised. Callers who passed only one of the two see no change.

   This also changes the signature's default from `1.0` to `None`, so anyone
   reading `sigma` off the signature sees a different value. Both the score shift
   and the default change are the documented Section 1.2 exception 3.

   **The parameter order does not change.** `sigma` stays third, ahead of
   `mask`. Reordering to `(obj, grid, mask, sigma, ...)` would break every
   positional caller of `coverage(mol, grid, 1.0)` by binding `1.0` to `mask`,
   which is a silent wrong-answer change, not a documented exception.

3. **Dead duplicate.** `tests/python/test_maptitude.py` defines `_has_openeye()` at `:11-17`, uses it at `:174`, then **redefines it at `:205-211`** where nothing calls it. Delete the second definition.

Note: the missing `"adaptive"` entry in `rscc`'s `_radius_map` (`swig/maptitude.i:898-902`) is **deliberately left alone**. It is not a typo — the RSCC switch at `src/Metric.cpp:140-147` has no `ADAPTIVE` branch, so adding the map entry would return a `BINNED` number labeled `adaptive`. A `KeyError` is the better outcome until the C++ branch is implemented. Spec Section 4.4 defers both to the correctness phase; they must be fixed together.

- [ ] **Step 1: Write the failing tests**

Create `tests/python/test_wrapper_hygiene.py`:

```python
"""The Python wrappers must not mutate the options objects they are given."""

from __future__ import annotations

import pytest

import maptitude

oechem = pytest.importorskip("openeye.oechem")
oegrid = pytest.importorskip("openeye.oegrid")


@pytest.fixture()
def scoring_inputs():
    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, (0.0, 0.0, 0.0))
    obs = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 0.5)
    calc = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 0.5)
    for i in range(obs.GetSize()):
        obs.SetValue(i, 1.0)
        calc.SetValue(i, 1.0)
    return mol, obs, calc


def test_rscc_does_not_mutate_caller_options(scoring_inputs) -> None:
    mol, obs, calc = scoring_inputs
    options = maptitude.RsccOptions()
    before = options.GetAtomRadiusMethod()
    maptitude.rscc(mol, obs, 2.0, calc_grid=calc, atom_radius="fixed", options=options)
    assert options.GetAtomRadiusMethod() == before


def test_rsr_does_not_mutate_caller_options(scoring_inputs) -> None:
    mol, obs, calc = scoring_inputs
    options = maptitude.RsrOptions()
    before = options.GetAtomRadiusMethod()
    maptitude.rsr(mol, obs, 2.0, calc_grid=calc, atom_radius="fixed", options=options)
    assert options.GetAtomRadiusMethod() == before


def test_coverage_does_not_mutate_caller_options(scoring_inputs) -> None:
    mol, obs, _ = scoring_inputs
    options = maptitude.CoverageOptions()
    options.SetSigma(2.0)
    maptitude.coverage(mol, obs, sigma=0.5, options=options)
    assert options.GetSigma() == pytest.approx(2.0)


def test_coverage_sigma_defaults_to_the_options_value(scoring_inputs) -> None:
    """Omitting sigma must leave the options object's value in force."""
    mol, obs, _ = scoring_inputs
    options = maptitude.CoverageOptions()
    options.SetSigma(3.0)
    with_options = maptitude.coverage(mol, obs, options=options)

    explicit = maptitude.coverage(mol, obs, sigma=3.0)
    assert with_options.overall == pytest.approx(explicit.overall)


@pytest.fixture()
def sigma_discriminating_inputs():
    """A grid on which coverage genuinely depends on sigma.

    `scoring_inputs` uses a uniform grid, where stddev is 0, the threshold is
    `mean` for every sigma, and coverage is 1.0 unconditionally. A sentinel test
    built on it passes with the bug still in place. This fixture instead fills a
    slab -1.0 <= x <= 1.0 with 1.0 and the rest with 0.0, which puts 1445 of the
    4913 voxels high: mean 0.294118, stddev 0.455645. An atom at the origin
    interpolates to exactly 1.0, so it is covered iff sigma < 1.549.
    """
    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, (0.0, 0.0, 0.0))
    obs = oegrid.OEScalarGrid(oechem.OEDoubleArray([-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]), 0.5)
    for i in range(obs.GetSize()):
        x, _, _ = obs.ElementToSpatialCoord(i)
        obs.SetValue(i, 1.0 if abs(x) <= 1.0 + 1e-9 else 0.0)
    return mol, obs


def test_the_sigma_fixture_actually_discriminates(sigma_discriminating_inputs) -> None:
    """Guard the guard: if this fails, the sentinel test below proves nothing."""
    mol, obs = sigma_discriminating_inputs
    at_one = maptitude.coverage(mol, obs, sigma=1.0)
    at_three = maptitude.coverage(mol, obs, sigma=3.0)
    assert at_one.overall == pytest.approx(1.0)
    assert at_three.overall == pytest.approx(0.0)


def test_coverage_accepts_an_explicit_sigma_of_one(sigma_discriminating_inputs) -> None:
    """sigma=1.0 was previously indistinguishable from omitting it."""
    mol, obs = sigma_discriminating_inputs
    options = maptitude.CoverageOptions()
    options.SetSigma(3.0)
    # An explicit 1.0 must override the options value, not be swallowed.
    # Old wrapper: `if sigma != 1.0` is False, so options' 3.0 wins -> 0.0.
    # Fixed wrapper: the explicit 1.0 reaches SetSigma -> 1.0.
    explicit_one = maptitude.coverage(mol, obs, sigma=1.0, options=options)
    assert explicit_one.overall == pytest.approx(1.0)
```

**Why the fixture is not uniform.** `src/Metric.cpp:679-681` computes
`threshold = mean + sigma * stddev` and scores each atom `rho >= threshold`.
On the uniform grid used by `scoring_inputs`, `stddev` is 0, so the threshold is
`mean` for every sigma and every atom scores 1.0. A sentinel test written
against that grid passes identically before and after the fix — it cannot fail,
so it proves nothing. The numbers in `sigma_discriminating_inputs` were computed
directly from `detail::compute_map_stats`'s population-stddev formula
(`include/maptitude/detail/ScoringHelpers.h:24-46`); recompute them if you
change the bounds, spacing, or slab width.

Check each wrapper's real keyword names in `swig/maptitude.i` before writing the calls — the parameter may be `atom_radius`, `radius_method`, or something else.

- [ ] **Step 2: Run and watch them fail**

```bash
.venv/bin/python -m pytest tests/python/test_wrapper_hygiene.py -v
```

Expected: the three mutation tests FAIL; `test_the_sigma_fixture_actually_discriminates` PASSES (it exercises no buggy path — it only proves the fixture is sensitive to sigma); and `test_coverage_accepts_an_explicit_sigma_of_one` FAILs with `0.0 != approx(1.0)`.

If `test_coverage_accepts_an_explicit_sigma_of_one` *passes* at this point, stop:
the fixture is not discriminating and the test is vacuous. Do not proceed to
Step 3 until you have seen it fail for the stated reason.

- [ ] **Step 3: Copy options before mutating in `rscc`**

At `swig/maptitude.i:904`, replace the in-place mutation. The `%pythoncode` block already has the options classes available:

**Keep the string/enum branch.** The live wrapper builds `_radius_map` as a
local dict *inside* `if isinstance(atom_radius, str):`, then falls through with
the enum value unchanged when the caller passed `AtomRadius_SCALED` directly.
Indexing `_radius_map[atom_radius]` unconditionally would raise `KeyError` on
every enum caller. Change only the mutation target:

```python
    if atom_radius is not None:
        if isinstance(atom_radius, str):
            _radius_map = {
                "fixed": AtomRadius_FIXED,
                "scaled": AtomRadius_SCALED,
                "binned": AtomRadius_BINNED,
            }
            atom_radius = _radius_map[atom_radius.lower()]
        # Copy: mutating the caller's options object would leak this call's
        # settings into their next call.
        options = _copy_rscc_options(options)
        options.SetAtomRadiusMethod(atom_radius)
```

The dict body is unchanged from the current `swig/maptitude.i:898-902` —
notably it still has no `"adaptive"` key, which is deliberate (see the note
below). Add a module-level helper in the same `%pythoncode` block:

```python
def _copy_rscc_options(options):
    """Return a copy of an RsccOptions so callers' objects are never mutated.

    :param options: Source options.
    :returns: An independent copy carrying the same settings.
    """
    copied = RsccOptions()
    copied.SetAtomRadiusMethod(options.GetAtomRadiusMethod())
    copied.SetFixedAtomRadius(options.GetFixedAtomRadius())
    copied.SetAtomRadiusScaling(options.GetAtomRadiusScaling())
    return copied
```

If `RsccOptions` has a SWIG-generated copy constructor (`RsccOptions(options)`), prefer it — it cannot fall out of date when a field is added. Check by trying it in the REPL:

```bash
.venv/bin/python -c "import maptitude; o = maptitude.RsccOptions(); print(maptitude.RsccOptions(o).GetFixedAtomRadius())"
```

If that works, the helper reduces to `return RsccOptions(options)` and the field-by-field version is unnecessary. **Prefer the copy constructor** — a hand-written copy silently drops any field added later.

- [ ] **Step 4: Do the same for `rsr`**

At `swig/maptitude.i:934`, replace the in-place mutation the same way:

```python
    if atom_radius is not None:
        if isinstance(atom_radius, str):
            _radius_map = {
                "fixed": AtomRadius_FIXED,
                "scaled": AtomRadius_SCALED,
                "binned": AtomRadius_BINNED,
                "adaptive": AtomRadius_ADAPTIVE,
            }
            atom_radius = _radius_map[atom_radius.lower()]
        # Copy: mutating the caller's options object would leak this call's
        # settings into their next call.
        options = _copy_rsr_options(options)
        options.SetAtomRadiusMethod(atom_radius)
```

There is no `_rsr_radius_map`. Both wrappers name their local dict
`_radius_map`; they are separate local variables in separate function bodies,
and the only difference is that `rsr`'s has an `"adaptive"` key (correct — the
RSR path implements that branch at `src/Metric.cpp:251`). Reproduce the dict
above verbatim; do not consolidate the two maps into one module-level constant
in this task, because the two key sets are deliberately different and merging
them would silently give `rscc` an `"adaptive"` entry it must not have.

Add the matching helper next to `_copy_rscc_options`. `RsrOptions` exposes exactly three settings (`include/maptitude/RsrOptions.h:24-31`):

```python
def _copy_rsr_options(options):
    """Return a copy of an RsrOptions so callers' objects are never mutated.

    :param options: Source options.
    :returns: An independent copy carrying the same settings.
    """
    copied = RsrOptions()
    copied.SetAtomRadiusMethod(options.GetAtomRadiusMethod())
    copied.SetFixedAtomRadius(options.GetFixedAtomRadius())
    copied.SetAtomRadiusScaling(options.GetAtomRadiusScaling())
    return copied
```

As in Step 3, prefer `RsrOptions(options)` if SWIG generated a copy constructor:

```bash
.venv/bin/python -c "import maptitude; o = maptitude.RsrOptions(); print(maptitude.RsrOptions(o).GetFixedAtomRadius())"
```

- [ ] **Step 5: Replace the coverage sentinel**

At `swig/maptitude.i:964-980`, change the default value of `sigma` and the
body. **Do not reorder the parameters.** The live signature is
`coverage(obj, grid, sigma=1.0, mask=None, options=None)`; moving `sigma`
behind `mask` would silently reinterpret every existing positional call —
`coverage(mol, grid, 1.0)` would pass `1.0` as the atom mask. The only change
this task is allowed to make to the signature is `1.0` becoming `None`. Keep
the first parameter named `obj`, matching the other four wrappers:

```python
def coverage(obj, grid, sigma=None, mask=None, options=None):
    """Coverage: fraction of atoms observed in density.

    :param obj: Input molecule.
    :param grid: Observed electron density map.
    :param sigma: Number of standard deviations above mean. When None, the
        value carried by ``options`` is used. An explicit value overrides it.
    :param mask: Optional atom predicate.
    :param options: CoverageOptions configuration object. Never mutated.
    :returns: DensityScoreResult with coverage fractions.
    """
    if options is None:
        options = CoverageOptions()
    if sigma is not None:
        options = _copy_coverage_options(options)
        options.SetSigma(sigma)
    return _cpp_coverage(obj, grid, mask, options)
```

with the matching helper:

```python
def _copy_coverage_options(options):
    """Return a copy of a CoverageOptions so callers' objects are never mutated.

    :param options: Source options.
    :returns: An independent copy carrying the same settings.
    """
    copied = CoverageOptions()
    copied.SetSigma(options.GetSigma())
    return copied
```

Again, prefer `CoverageOptions(options)` if the copy constructor exists. The
`_cpp_coverage(obj, grid, mask, options)` call keeps its existing argument
order — that is the C++ binding's order and it is unrelated to the Python
signature's.

- [ ] **Step 6: Remove the dead duplicate**

Delete the second `_has_openeye()` definition at `tests/python/test_maptitude.py:205-211`. Confirm first that nothing between `:205` and end-of-file calls it:

```bash
grep -n "_has_openeye" tests/python/test_maptitude.py
```

Expected before the edit: a definition at `:11`, a use at `:174`, a definition at `:205`. After: only the first two. Do not touch `tests/python/test_validation.py`, which has its own local `_has_openeye` at `:20-26` and carries uncommitted user changes.

- [ ] **Step 7: Rebuild and run**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -m pytest tests/python/test_wrapper_hygiene.py -v
.venv/bin/python -m pytest tests/python/ -v
```

Expected: all pass.

- [ ] **Step 8: Confirm neutrality**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: unchanged. These are Python-layer changes; the C++ pins cannot move.

The sigma sentinel change **does move scores** in one case: an explicit `sigma=1.0` alongside an `options` object carrying a different sigma. Previously the explicit value was ignored and the options value set the threshold; now the explicit value wins. That is documented Section 1.2 exception 3 — record it as a score change, not as neutral. Every other call shape is unaffected.

- [ ] **Step 9: Commit**

```bash
git add swig/maptitude.i tests/python/test_maptitude.py tests/python/test_wrapper_hygiene.py
git commit -m "fix: stop mutating caller options and replace the coverage sigma sentinel"
```

---

## Phase E — The neutrality gate (spec Section 6, sequencing step 4)

### Task 17: Reconcile every pin against the documented exceptions

**Risk tier:** standard — no production code changes; this is the audit that decides whether Phase 1's central claim holds.

**Files:**
- Modify: `tests/cpp/pin_values.h` (only if a drift is accepted)
- Create: nothing.

**Interfaces:**
- Consumes: every pin from Tasks 4 and 5, and every fix from Tasks 7-16.
- Produces: a written reconciliation recorded in the commit message and carried into `CHANGELOG.md` (Task 20).

**What this task is for.** Phase 1's claim is: *no metric value changed, except four documented cases*. Tasks 8-16 each ran the suite and each said "green" — but a task-local check can miss a drift that only appears in combination, and `pin_values.h` was legitimately regenerated once (Task 9). This is the single point where the claim is verified against the whole diff rather than one change at a time.

**The four permitted exceptions** (spec Section 1.2):

| # | Exception | Where it lands | Score impact |
| --- | --- | --- | --- |
| 1 | Non-orthorhombic cells rejected | Task 9 | Removes `FC_MONOCLINIC_*`; no other value moves |
| 2 | `wrap_and_pad_grid` nullptr disambiguated | Task 12 | Empty atom set throws instead of returning the grid; no score |
| 3 | `coverage` sigma sentinel | Task 16 | Signature default `1.0` → `None`; **scores move** when `sigma=1.0` is passed alongside an `options` with a different sigma |
| 4 | `OEGridSameGeometry` strictness | Task 12 | Near-equal spacings now rejected; no score |

Only exception 1 touches a pin at all. Exception 3 moves scores for callers, but
no pin exercises it: every pinned `coverage` value is generated from C++, which
never went through the Python sentinel, and the C++ pins pass sigma through
`CoverageOptions` directly. **Every pinned value other than the `FC_MONOCLINIC_*`
set removed in Task 9 must be bit-identical to what Task 4 and Task 5 committed.**

Before relying on that, confirm it rather than assuming: `grep -n "COVERAGE" tests/cpp/pin_values.h`
and check each generating call in `tests/cpp/generate_pins.cpp` uses the C++
`Coverage(...)` entry point with an explicit `CoverageOptions`. If any pin were
generated through the Python wrapper, exception 3 would move it and the
bit-identical claim would be false.

- [ ] **Step 1: Confirm the pin file changed exactly once and only as expected**

```bash
git log --oneline -- tests/cpp/pin_values.h
```

Expected: **three** commits, in this order (newest first):

| Commit | Task | What it did |
| --- | --- | --- |
| 3rd | Task 9 | Removed the four `FC_MONOCLINIC_*` pins |
| 2nd | Task 5 | Added the `FC_*` density pins |
| 1st | Task 4 | Created the file with the eleven metric pins |

Task 4 creates the file and Task 5 appends to it in a separate commit, so the
baseline for "nothing drifted" is the **Task 5** commit, not the Task 4 one.
Diffing from Task 4 would sweep in every `FC_ORTHORHOMBIC_*` addition Task 5
legitimately made and drown the signal. A fourth commit means an undocumented
regeneration; investigate it before continuing.

```bash
git log --oneline -- tests/cpp/pin_values.h | sed -n '2p'   # the Task 5 commit
git diff <task-5-commit>..HEAD -- tests/cpp/pin_values.h
```

Expected: only the four `FC_MONOCLINIC_*` lines removed, nothing added, no
literal changed. **Any changed numeric literal is a neutrality violation** — trace it to the task that caused it and either revert that change or escalate it as a fifth exception requiring the user's decision.

- [ ] **Step 2: Regenerate from scratch and diff against the committed file**

The committed pins came from the pre-fix binary. Generate a fresh set from the post-fix binary and compare:

```bash
cmake --build build-debug -j
./build-debug/tests/cpp/maptitude_pin_generator > /tmp/pins_after.h
diff tests/cpp/pin_values.h /tmp/pins_after.h && echo "IDENTICAL"
```

Expected: `IDENTICAL`. This is the strongest form of the neutrality check — stronger than the tolerance-based test assertions, because it compares the 17-digit representations exactly.

If the diff is non-empty, read it carefully. A difference in the last digit or two of an `FC_*` value is plausible after the FFTW refactor if the compiler reordered a floating-point expression; a difference in a metric value is not. Either way, decide deliberately:

- **Last-digit `FC_*` drift only** — acceptable, the pin tolerance is `1e-6`. Record the magnitude in the commit message. Do not regenerate; the committed pins still pass.
- **Any metric drift, or any drift beyond a few ULP** — stop and localize it. Do not bisect by mutating this working tree: it carries six unrelated uncommitted files, and `git stash` / `git checkout` would sweep them up. Two safe routes:

  1. **Read first.** `git log --oneline <task-5-commit>..HEAD` lists the Phase C/D commits. `git show <commit>` each one and ask which could plausibly move a number. Most cannot — Tasks 7, 10, 11, 13, 14, and 16 touch no arithmetic at all.
  2. **Bisect in a scratch worktree** if reading is inconclusive:

     ```bash
     git worktree add /tmp/maptitude-bisect <task-5-commit>
     ```

     Build and run the generator there, then `git -C /tmp/maptitude-bisect checkout <next-commit>` and repeat. The scratch tree is a separate checkout, so switching commits inside it cannot touch your working files. Remove it when done: `git worktree remove /tmp/maptitude-bisect`.

- [ ] **Step 3: Run the whole suite from a clean build**

An incremental build can hide a stale object file.

```bash
rm -rf build-verify
cmake -S . -B build-verify -DCMAKE_BUILD_TYPE=Debug -DMAPTITUDE_BUILD_TESTS=ON \
  -DOPENEYE_ROOT="${OPENEYE_ROOT}" -DMAPTITUDE_BUILD_PYTHON=OFF
cmake --build build-verify -j
ctest --test-dir build-verify --output-on-failure
```

Expected: all green. Compare the total against the Phase B baseline from Task 6 Step 8, plus the tests added in Tasks 8-16.

The Python bindings are off here deliberately: this step verifies the C++ suite, and Step 4 below exercises the Python layer through a real editable install rather than through this build directory.

- [ ] **Step 4: Run the Python suite from a clean install**

```bash
uv pip install --python .venv/bin/python -e . --no-build-isolation --force-reinstall
.venv/bin/python -m pytest tests/python/ -v
```

Expected: all green or cleanly skipped. `tests/python/test_validation.py` may still skip on missing `assets/mapq`; that is pre-existing.

- [ ] **Step 5: Read the whole Phase C+D diff**

```bash
git diff <task-6-commit>..HEAD --stat
git diff <task-6-commit>..HEAD -- src/ include/ swig/
```

Read it, do not skim. For each hunk ask: *could this change a number?* Expected findings: the orthorhombic guard (exception 1), and nothing else. Validation throws, RAII conversions, type checks, and copy-instead-of-swap are all value-preserving by construction — if a hunk is not obviously so, say why in the reconciliation.

Weight this reading by the coverage gaps Task 5 Step 7 recorded. Retrieve them:

```bash
git log --grep="pin DensityCalculator output" -1 --format=%B
```

A hunk in a file the pins cover is checked by Step 2's byte-exact diff. A hunk in a file the report flagged as under 40 percent covered is **not** — Step 2 passing tells you nothing about it, and this manual read is the only evidence there is. Say so explicitly in the reconciliation rather than letting `IDENTICAL` imply coverage the pins do not have. This is spec Section 8's "pin coverage is not proof" made concrete.

- [ ] **Step 6: Write the reconciliation**

Record the result in a commit message on an empty commit, so it is durable and greppable even though no file changed:

```bash
git commit --allow-empty -F - <<'EOF'
chore: reconcile Phase 1 pins against the documented exceptions

Regenerated pin_values.h from the post-fix binary and diffed against the
pre-fix file committed before any behavior change.

Result: identical apart from the removal of FC_MONOCLINIC_{SUM,SUM_SQ,MIN,MAX}.

Exceptions taken, all documented in the Phase 1 spec section 1.2:
  1. Non-orthorhombic cells now raise CellError (capability regression).
  2. wrap_and_pad_grid raises StructureError on an empty heavy-atom set;
     nullptr now means only "no padding needed".
  3. coverage(sigma=...) defaults to None rather than 1.0.
  4. Grid combination requires exact geometry equality via OEGridSameGeometry.

Exception 1 is the only one that removes a pin.
Exception 3 changes returned scores for one Python call shape --
coverage(sigma=1.0, options=<an options carrying a different sigma>) --
because the explicit argument now wins over the options value instead of
being discarded. No C++ pin exercises that path, so no pinned value moved.
Exceptions 2 and 4 change rejection behavior and contracts, not scores.
No other pinned value moved.

Limits of this claim: the pin corpus covers NN% of src/ by line. The files
below 40% are <list from Task 5 step 7>. Changes in those files were
reviewed by reading the diff, not by pin evidence.
EOF
```

Three slots in that template are filled at commit time, not copied literally:

- the `Result:` line — what you actually observed;
- `NN%` — the overall `src/` line-coverage figure Task 5 Step 7 measured;
- `<list from Task 5 step 7>` — the names of the files under 40 percent.

Both coverage figures are in the body of Task 5's commit; recover them with
`git log --format=%B -1 <task-5-commit>` rather than re-running the coverage
build. **If a drift was accepted, say what it was and how large** — an
inaccurate reconciliation is worse than none, because everything downstream
trusts it. Do not commit a template still containing `NN%` or an angle-bracket
slot.

---

## Phase F — CI (spec Section 2, sequencing step 5)

### Task 18: Run the C++ tests in CI

**Risk tier:** standard — new workflow file; nothing else depends on it, but a broken workflow that always passes is worse than no workflow.

**Files:**
- Create: `.github/workflows/cpp-tests.yml`

**Interfaces:**
- Consumes: the `MAPTITUDE_BUILD_TESTS=ON` CMake option (`CMakeLists.txt:15`) and the `OPENEYE_ROOT` convention from Task 1.
- Produces: nothing consumed by later tasks.

**Why a new workflow file.** `.github/workflows/build-wheels.yml:3-6` triggers only on `v*` tags and `workflow_dispatch`. It never runs on a push or a pull request, and it never invokes `ctest` — so the entire C++ suite, including everything Phase B added, runs nowhere but a developer's laptop. Adding a job to that workflow would inherit its trigger and stay just as invisible.

**Why not just add `ctest` to the existing wheel jobs.** They cannot run it. `pyproject.toml:34` sets `build.targets = ["maptitude_python"]`, which scopes the scikit-build-core build to the extension module alone — `maptitude_tests` is never compiled in any wheel job. Widening that target list would make every shipped wheel build GoogleTest, which is the wrong trade. The new job configures CMake directly with `-DMAPTITUDE_BUILD_TESTS=ON`, bypassing scikit-build-core entirely, and the wheel jobs keep building only what ships.

**SDK acquisition** mirrors `build-wheels.yml`'s existing Linux job — the GCS bucket, the Workload Identity auth, the bearer-token `curl`, the `--strip-components=2` extraction, the license file. Read that job (`build-wheels.yml:17-33` and the "Download OpenEye SDK from GCS" step) and copy its mechanics rather than inventing a new approach.

**One thing must not be copied: the destination.** That job extracts to `/opt/openeye` because it runs inside a `manylinux` container as root. This job runs directly on `ubuntu-latest`, where `/opt` is root-owned and `mkdir -p /opt/openeye` fails outright. Use `${RUNNER_TEMP}/openeye` instead — writable, auto-cleaned, no `sudo`.

**A GitHub Actions constraint that shapes the file:** the `env` context is **not available** in `jobs.<id>.strategy`. A matrix entry cannot interpolate `${{ env.OPENEYE_VERSION }}`. Compose the tarball name inside a step, where shell expansion works, from a matrix-supplied platform suffix plus the environment variable.

- [ ] **Step 1: Read the existing Linux job**

```bash
sed -n '1,60p' .github/workflows/build-wheels.yml
grep -n "Download OpenEye SDK" -A 15 .github/workflows/build-wheels.yml | head -40
```

Note the bucket name, the curl invocation, the extraction path, and the license handling. Reuse them verbatim where you can.

- [ ] **Step 2: Write the workflow**

Create `.github/workflows/cpp-tests.yml`:

```yaml
name: C++ tests

# build-wheels.yml only fires on v* tags, so nothing runs the C++ suite on a
# normal change. This job does.
on:
  push:
    branches: [master]
  pull_request:
  workflow_dispatch:

env:
  GCS_BUCKET: openeye-sdks
  OPENEYE_VERSION: "2026.1.0"

jobs:
  ctest:
    runs-on: ubuntu-latest
    permissions:
      contents: read
      id-token: write  # Required for Workload Identity Federation
    strategy:
      fail-fast: false
      matrix:
        include:
          - name: linux-x64
            sdk_suffix: redhat-RHEL8-g++8.5-x64
    steps:
      - uses: actions/checkout@v4

      - name: Install build dependencies
        run: |
          sudo apt-get update
          sudo apt-get install -y cmake ninja-build libfftw3-dev

      - name: Authenticate to Google Cloud
        id: gcp-auth
        uses: google-github-actions/auth@v3
        with:
          workload_identity_provider: ${{ secrets.GCP_WORKLOAD_IDENTITY_PROVIDER }}
          service_account: ${{ secrets.GCP_SERVICE_ACCOUNT }}
          token_format: access_token

      - name: Download the OpenEye SDK
        run: |
          set -euo pipefail
          # The env context is unavailable in jobs.<id>.strategy, so the tarball
          # name is composed here rather than hardcoded in the matrix. This is
          # what let the SDK version drift out of sync with env.OPENEYE_VERSION.
          SDK="OpenEye-toolkits-${OPENEYE_VERSION}-${{ matrix.sdk_suffix }}.tar.gz"
          echo "Fetching ${SDK}"
          mkdir -p "${RUNNER_TEMP}/openeye"
          curl -fsSL \
            -H "Authorization: Bearer ${{ steps.gcp-auth.outputs.access_token }}" \
            "https://storage.googleapis.com/${GCS_BUCKET}/${SDK}" \
            -o "${RUNNER_TEMP}/openeye.tar.gz"
          tar -xzf "${RUNNER_TEMP}/openeye.tar.gz" -C "${RUNNER_TEMP}/openeye" --strip-components=2
          ls -la "${RUNNER_TEMP}/openeye/"

      - name: Download the OpenEye license
        run: |
          set -euo pipefail
          curl -fsSL \
            -H "Authorization: Bearer ${{ steps.gcp-auth.outputs.access_token }}" \
            "https://storage.googleapis.com/${GCS_BUCKET}/oe_license.txt" \
            -o "${RUNNER_TEMP}/openeye/oe_license.txt"

      - name: Assert the SDK version
        run: |
          set -euo pipefail
          ROOT="${RUNNER_TEMP}/openeye"
          test -d "${ROOT}/include" || { echo "SDK layout unexpected"; ls -laR "${ROOT}" | head -50; exit 1; }
          test -d "${ROOT}/lib"     || { echo "SDK layout unexpected"; ls -laR "${ROOT}" | head -50; exit 1; }

          # The SDK ships its own README naming the release:
          #   "Welcome to the OpenEye Toolkits v2026.1.0 for <platform>."
          # Assert against that, not against the tarball name we asked for --
          # the tarball name is our input, so matching it proves nothing.
          README="$(find "${ROOT}" -maxdepth 2 -name README.txt -print -quit)"
          if [ -z "${README}" ]; then
            echo "FAIL: no README.txt in the extracted SDK; cannot confirm the version"
            ls -laR "${ROOT}" | head -50
            exit 1
          fi
          echo "SDK README: ${README}"
          grep -F "OpenEye Toolkits v${OPENEYE_VERSION}" "${README}" || {
            echo "FAIL: extracted SDK is not ${OPENEYE_VERSION}"
            head -3 "${README}"
            exit 1
          }

      - name: Configure
        env:
          OPENEYE_ROOT: ${{ runner.temp }}/openeye
        run: |
          cmake -S . -B build -G Ninja \
            -DCMAKE_BUILD_TYPE=Release \
            -DMAPTITUDE_BUILD_TESTS=ON \
            -DMAPTITUDE_BUILD_PYTHON=OFF

      - name: Build
        run: cmake --build build --parallel

      - name: Run ctest
        env:
          OE_LICENSE: ${{ runner.temp }}/openeye/oe_license.txt
        run: ctest --test-dir build --output-on-failure
```

Three things in that workflow are not incidental:

**`${RUNNER_TEMP}`, not `/opt`.** This job runs directly on `ubuntu-latest`, not
in a container. `/opt` is root-owned there, so `mkdir -p /opt/openeye` fails with
`Permission denied` on the very first SDK step. The `build-wheels.yml` Linux job
gets away with `/opt` because it runs inside a `manylinux` container as root.
`${RUNNER_TEMP}` is writable, is cleaned up automatically, and needs no `sudo`.

**`-DMAPTITUDE_BUILD_PYTHON=OFF`.** `CMakeLists.txt:16` defaults it to `ON`, and
`:49-50` then runs
`find_package(Python3 COMPONENTS Interpreter Development REQUIRED)`. The
`Development` component needs the CPython headers, which this job never
installs — it installs only `cmake`, `ninja-build`, and `libfftw3-dev`. Turning
Python off is also correct on the merits: this is the C++ suite. With
`OPENEYE_USE_SHARED` unset the `find_package(OpenEyePython REQUIRED)` at
`CMakeLists.txt:54-55` is skipped too, so the job needs no Python at all.

**The version assertion hard-fails.** Every branch either confirms
`OpenEye Toolkits v${OPENEYE_VERSION}` in the SDK's own README or calls `exit 1`.
An assertion that degrades to a printed note when it cannot find its evidence is
not an assertion — a silently mis-versioned SDK is exactly the failure this step
exists to catch, and it is also spec Section 7 criterion 9. Do not soften any of
these branches to a warning. (A compiled probe calling
`OEChem::OEChemGetRelease()` would be stronger still, but it needs
platform-specific static-link ordering that would make this step fragile; the
README ships with the SDK and is unambiguous.)

If a future SDK drops `README.txt`, replace the check — do not delete it.

**The bucket is private — the auth step is not optional.** `build-wheels.yml`
authenticates via Workload Identity Federation and passes the resulting access
token as a bearer header on *both* curls (`build-wheels.yml:52-58` for the auth
step, `:67-75` and `:78-84` for the two downloads). An unauthenticated `curl`
to the same URL returns 403, so the workflow above copies all three pieces:
the `id-token: write` permission, the `google-github-actions/auth@v3` step,
and the `Authorization: Bearer` header. The license comes from the same bucket
as `oe_license.txt`, not from a repository secret — there is no
`secrets.OE_LICENSE`.

**`--strip-components=2`, matching `build-wheels.yml:74`.** The tarball nests
the SDK two directories deep. Stripping only one leaves
`${RUNNER_TEMP}/openeye/<inner>/include`, and the `test -d "${ROOT}/include"`
assertion in the next step catches it — that assertion is there precisely so a
layout surprise fails loudly instead of producing a confusing CMake error. The
`find -maxdepth 2 -name README.txt` in the same step tolerates one extra level
while still reporting the mismatch through the `ls -laR` dump.

One thing genuinely cannot be confirmed from this machine:

- **The 2026.1.0 Linux x64 suffix.** `build-wheels.yml:24` hardcodes `OpenEye-toolkits-2025.2.1-redhat-RHEL8-g++8.5-x64.tar.gz`, so `redhat-RHEL8-g++8.5-x64` is the 2025.2.1 suffix. Suffixes change between releases: the macOS one went from `macOS-14.8-clang++16-universal` (2025.2.1) to `macOS-14-clang++16-universal` (2026.1.0), verified against the local install. The first CI run is the test. If the download 404s, list the bucket or check the OpenEye download page for the exact name and correct the matrix entry.

- [ ] **Step 3: Validate the YAML locally**

```bash
.venv/bin/python -c "import yaml, sys; yaml.safe_load(open('.github/workflows/cpp-tests.yml')); print('valid YAML')"
```

If `actionlint` is available, run it too:

```bash
actionlint .github/workflows/cpp-tests.yml
```

- [ ] **Step 4: Sanity-check the same steps locally**

The workflow's core is a configure/build/ctest triple that Task 1 already proved works. Confirm the Release configuration builds too — the local work has all been Debug:

```bash
cmake -S . -B build-release-check -DCMAKE_BUILD_TYPE=Release -DMAPTITUDE_BUILD_TESTS=ON \
  -DOPENEYE_ROOT="${OPENEYE_ROOT}" -DMAPTITUDE_BUILD_PYTHON=OFF
cmake --build build-release-check -j
ctest --test-dir build-release-check --output-on-failure
```

Expected: all green. A Release-only failure usually means a test depends on an assertion that `NDEBUG` compiles out, or a floating-point difference from `-O2` — the `FC_*` pins have a `1e-6` tolerance for exactly this reason. If a metric pin fails only in Release, report it: that is a real finding, not a tolerance to widen.

```bash
rm -rf build-release-check
```

- [ ] **Step 5: Commit**

```bash
git add .github/workflows/cpp-tests.yml
git commit -m "ci: run the C++ test suite on push and pull request"
```

- [ ] **Step 6: Note what cannot be verified locally**

Record in the handoff: the workflow's SDK download, license handling, and secret name are unverified until it runs on GitHub. The first push will either pass or fail on the tarball name. Do not claim CI works before it has run.

---

### Task 19: Raise every OpenEye selector to 2026.1.0

**Risk tier:** standard — touches every platform's build in CI plus the shipped wheel's dependency floor; the SDK pin and the Python floor must land in the same commit.

**Files:**
- Modify: `.github/workflows/build-wheels.yml` (`:8-10`, `:24`, `:32`, `:205`, `:314`, `:318-323`, `:344`)
- Modify: `.github/workflows/cpp-tests.yml` (already 2026.1.0 from Task 18 — verify)
- Modify: `pyproject.toml:26`
- Modify: `python/pyproject.toml:10`
- Modify: `README.md:27`

**There are two package manifests, not one.** `python/pyproject.toml` is a real,
git-tracked, setuptools-backed manifest — and a vrzn-managed version location
(`vrzn.toml:5-7`). It carries its own `dependencies = ["openeye-toolkits>=2025.2"]`
at `:10`, independent of the root manifest's copy at `:26`. Updating only the
root one leaves a second install path advertising the old toolkit. Both move in
this task's single commit.

**Interfaces:**
- Consumes: `.github/workflows/cpp-tests.yml`, created by Task 18. Step 7 edits that file's OpenEye selector, so Task 18 must be committed first. Nothing else.
- Produces: nothing consumed by later tasks. Task 20 references the version in the CHANGELOG.

**Why the SDK bump and the `pyproject.toml` floor must land together.** Linux and macOS wheels link OpenEye **shared**, not static. `pyproject.toml:44` sets `OPENEYE_USE_SHARED = "ON"`, and `scripts/build_python.py:417` sets `use_shared = 'OFF' if platform.system() == 'Windows' else 'ON'`. So:

| Build | Linking | `_check_openeye_version()` |
| --- | --- | --- |
| Linux wheel | shared | **active** |
| macOS wheel | shared | **active** |
| Windows wheel | static | inert (early-returns on `OPENEYE_LIBRARY_TYPE != 'SHARED'`) |
| Local editable | follows `OPENEYE_USE_SHARED` | usually active |

`python/maptitude/__init__.py:257-292` compares `_build_info.OPENEYE_BUILD_VERSION`'s major.minor against the installed `openeye-toolkits` version and emits a `RuntimeWarning` on mismatch, at import, for the majority of users. Build the wheel against the 2026.1.0 SDK while leaving `dependencies = ["openeye-toolkits>=2025.2"]` and every user on 2025.2 gets a warning on `import maptitude` — with a shared-library ABI mismatch behind it. One commit, both changes.

**Every selector that must move.** Grep before editing; the line numbers below are from commit `5848b0d`.

| File | Line | Current | New |
| --- | --- | --- | --- |
| `build-wheels.yml` | `:10` | `OPENEYE_VERSION: "2025.2.1"` | `"2026.1.0"` |
| `build-wheels.yml` | `:24` | `sdk: OpenEye-toolkits-2025.2.1-redhat-RHEL8-g++8.5-x64.tar.gz` | derive from `${OPENEYE_VERSION}` + suffix |
| `build-wheels.yml` | `:32` | `sdk: OpenEye-toolkits-2025.2.1-Ubuntu-22.04-g++11.11-aarch64.tar.gz` | derive |
| `build-wheels.yml` | `:205` | macOS tarball, hardcoded | derive |
| `build-wheels.yml` | `:314`, `:318-323`, `:344` | `vars.SDK_BUCKET` / `vars.SDK_WINDOWS` / `vars.OPENEYE_VERSION` | **owner action** — repository variables, outside the repo |
| `pyproject.toml` | `:26` | `openeye-toolkits>=2025.2` | `openeye-toolkits>=2026.1` |
| `python/pyproject.toml` | `:10` | `openeye-toolkits>=2025.2` | `openeye-toolkits>=2026.1` |
| `README.md` | `:27` | "OpenEye Toolkits 2025.2 or later" | "2026.1 or later" |

Two files that will match the grep but must **not** change:

| File | Line | Why it stays |
| --- | --- | --- |
| `CMakePresets.json` | `:13` | An absolute `OPENEYE_ROOT` pointing at a 2025.2.1 tree. Task 1 Step 2 already deleted this line; if it is still here, Task 1 was not completed. |
| `tests/python/test_package_imports.py` | `:107` | A synthetic string written into a fake `_build_info.py` inside a tmpdir fixture. It is arbitrary test data for the version-mismatch path, not a selector. Changing it to `2026.1.0` would weaken the test by making the fake agree with reality. |

The Windows job's three `vars.*` references cannot be read or changed from the repository. **They are an owner action**, and the version-assertion step added below is the backstop that turns a silently stale variable into a red build.

**Platform suffixes are not stable across releases.** Verified locally: the macOS tarball for 2026.1.0 is `OpenEye-toolkits-2026.1.0-macOS-14-clang++16-universal.tar.gz` — `macOS-14`, where 2025.2.1 used `macOS-14.8`. The install also lives under a different parent directory. Do not assume the Linux suffixes carried over; the first CI run confirms them.

- [ ] **Step 1: Find every selector**

```bash
grep -rn "2025\.2" .github/ pyproject.toml README.md python/ scripts/ CMakeLists.txt
```

Expected: the rows in the table above. **If the grep finds a selector not in the table, add it** — the table came from one reading and may be incomplete.

- [ ] **Step 2: Bump the workflow environment version**

In `.github/workflows/build-wheels.yml:8-10`:

```yaml
env:
  GCS_BUCKET: openeye-sdks
  OPENEYE_VERSION: "2026.1.0"
```

- [ ] **Step 3: Derive the tarball names instead of hardcoding them**

This is the change that prevents the drift class from recurring. Replace each matrix `sdk:` entry with a platform suffix, and compose the filename in the download step where shell expansion works. For the Linux matrix at `:17-33`:

```yaml
        include:
          - name: linux-x64
            sdk_suffix: redhat-RHEL8-g++8.5-x64
            # ... keep every other key on this entry unchanged
          - name: linux-aarch64
            sdk_suffix: Ubuntu-22.04-g++11.11-aarch64
            # ... keep every other key on this entry unchanged
```

and in the "Download OpenEye SDK from GCS" step:

```yaml
      - name: Download OpenEye SDK from GCS
        run: |
          set -euo pipefail
          # Composed here, not in the matrix: the env context is unavailable in
          # jobs.<id>.strategy, which is why these names drifted from
          # env.OPENEYE_VERSION in the first place.
          SDK="OpenEye-toolkits-${OPENEYE_VERSION}-${{ matrix.sdk_suffix }}.tar.gz"
          echo "Fetching ${SDK}"
          mkdir -p /opt/openeye
          curl -fsSL \
            -H "Authorization: Bearer ${{ steps.gcp-auth.outputs.access_token }}" \
            "https://storage.googleapis.com/${GCS_BUCKET}/${SDK}" \
            -o /tmp/sdk.tar.gz
          # ... keep the existing extraction commands exactly as they are
```

The `Authorization: Bearer` header is not new — it is already on the live
curl at `build-wheels.yml:69-73` and the bucket is private, so dropping it
turns every download into a 403. Preserve the step's existing extraction and
destination logic; change only how `SDK` is obtained. Apply the same treatment
to the macOS job at `:205`, which hardcodes the whole macOS filename today.

**`/opt/openeye` is correct here, unlike in Task 18.** This job runs inside a
`manylinux` container as root, so `/opt` is writable. Task 18's new job runs
directly on `ubuntu-latest` and must use `${RUNNER_TEMP}`. Do not unify them.

- [ ] **Step 4: Add the version-assertion step**

After the "Install openeye-toolkits Python package" step in each job, add an
assertion. The existing step already prints `oechem.OEToolkitsGetRelease()`;
make it a hard check.

**The three jobs do not share an interpreter path or a version source, so this
step is not copy-pasteable.** The Linux job creates a virtualenv at `/opt/venv`
and adds it to `$GITHUB_PATH` (`build-wheels.yml:60-64`), and reads
`env.OPENEYE_VERSION`. The macOS job uses the runner's `python`/`pip` and also
reads `env.OPENEYE_VERSION` (`:219-226`). The Windows job uses bare
`python`/`pip` under bash and reads `vars.OPENEYE_VERSION` (`:360-367`).
Writing `/opt/venv/bin/python` into all three would fail on two of them. Use
the matching variant per job.

**Linux** (`/opt/venv/bin/python`, `env.OPENEYE_VERSION`):

```yaml
      - name: Assert the OpenEye version
        run: |
          set -euo pipefail
          EXPECTED="${OPENEYE_VERSION%.*}"   # e.g. 2026.1
          EXPECTED="$EXPECTED" /opt/venv/bin/python - <<'PY'
          import os, sys
          from openeye import oechem
          release = oechem.OEToolkitsGetRelease()
          expected = os.environ["EXPECTED"]
          print(f"OEToolkitsGetRelease() = {release!r}, expected prefix {expected!r}")
          if not release.startswith(expected):
              sys.exit(f"OpenEye version mismatch: {release} does not start with {expected}")
          PY
```

The heredoc is quoted (`<<'PY'`) and the expected value arrives through the
environment. An unquoted heredoc would let the shell expand `{release!r}` and
the f-strings before Python ever sees them.

**macOS** — identical except the interpreter is the runner's:

```yaml
      - name: Assert the OpenEye version
        run: |
          set -euo pipefail
          EXPECTED="${OPENEYE_VERSION%.*}"
          EXPECTED="$EXPECTED" python - <<'PY'
          import os, sys
          from openeye import oechem
          release = oechem.OEToolkitsGetRelease()
          expected = os.environ["EXPECTED"]
          print(f"OEToolkitsGetRelease() = {release!r}, expected prefix {expected!r}")
          if not release.startswith(expected):
              sys.exit(f"OpenEye version mismatch: {release} does not start with {expected}")
          PY
```

**Windows** — bare `python`, and the version comes from the repository variable
rather than the workflow `env` block. Declare `shell: bash` explicitly; the
Windows default is PowerShell:

```yaml
      - name: Assert the OpenEye version
        shell: bash
        env:
          OPENEYE_VERSION: ${{ vars.OPENEYE_VERSION }}
        run: |
          set -euo pipefail
          if [ -z "${OPENEYE_VERSION}" ]; then
            echo "::error::GitHub variable OPENEYE_VERSION is not set"
            exit 1
          fi
          EXPECTED="${OPENEYE_VERSION%.*}"
          EXPECTED="$EXPECTED" python - <<'PY'
          import os, sys
          from openeye import oechem
          release = oechem.OEToolkitsGetRelease()
          expected = os.environ["EXPECTED"]
          print(f"OEToolkitsGetRelease() = {release!r}, expected prefix {expected!r}")
          if not release.startswith(expected):
              sys.exit(f"OpenEye version mismatch: {release} does not start with {expected}")
          PY
```

This step is the backstop for the repository variables nobody can read from
here: if `vars.OPENEYE_VERSION` is still `2025.2.1`, the Windows build fails
loudly rather than shipping a wheel built against the wrong SDK.

Also assert the built wheel agrees, after the "Test wheel" step. Same
per-job interpreter split — `/opt/venv/bin/python` on Linux, `python` on macOS
and Windows (with `shell: bash` and `OPENEYE_VERSION` from `vars` on Windows):

```yaml
      - name: Assert the wheel records the expected SDK version
        run: |
          set -euo pipefail
          EXPECTED="${OPENEYE_VERSION%.*}" /opt/venv/bin/python - <<'PY'
          import os, sys
          from maptitude import _build_info
          expected = os.environ["EXPECTED"]
          actual = _build_info.OPENEYE_BUILD_VERSION
          print("OPENEYE_BUILD_VERSION =", actual)
          if not actual.startswith(expected):
              sys.exit(f"wheel built against {actual}, expected {expected}")
          PY
```

- [ ] **Step 5: Raise the dependency floor in both manifests**

`pyproject.toml:26`:

```toml
dependencies = ["openeye-toolkits>=2026.1"]
```

`pyproject.toml` carries uncommitted user changes — edit only this line.

`python/pyproject.toml:10`, which is a separate manifest with its own copy of
the same dependency:

```toml
dependencies = ["openeye-toolkits>=2026.1"]
```

`python/pyproject.toml` is **not** one of the six pre-dirty files, so a
whole-file `git add` is safe for it. Confirm both landed:

```bash
grep -n "openeye-toolkits" pyproject.toml python/pyproject.toml
```

Expected: two lines, both `>=2026.1`.

- [ ] **Step 6: Update the README requirement**

`README.md:27`, under `## Requirements`:

```markdown
- OpenEye Toolkits 2026.1 or later (with a valid license)
```

- [ ] **Step 7: Confirm the new `cpp-tests.yml` agrees**

```bash
grep -n "OPENEYE_VERSION" .github/workflows/cpp-tests.yml
```

Expected: `"2026.1.0"`. Task 18 wrote it that way; verify rather than assume.

- [ ] **Step 8: Verify no selector was missed**

```bash
grep -rn "2025\.2" . --exclude-dir=.git --exclude-dir=build --exclude-dir=build-debug \
  --exclude-dir=build-release --exclude-dir=docs --exclude-dir=.venv \
  --exclude-dir='*.egg-info'
```

Expected: exactly one match — `tests/python/test_package_imports.py:107`, the
synthetic fixture string from the table above, which stays. `CHANGELOG.md` may
also match once Task 20 writes its historical entries; this task runs first, so
it should not exist yet.

**Any other remaining match is a missed selector.** In particular, a match in
`pyproject.toml`, `python/pyproject.toml`, `CMakePresets.json`, `README.md`, or
anything under `.github/` means an edit above did not land.

- [ ] **Step 9: Validate and rebuild**

```bash
.venv/bin/python -c "import yaml; yaml.safe_load(open('.github/workflows/build-wheels.yml')); print('valid YAML')"
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -c "import maptitude; print(maptitude.__version__)"
.venv/bin/python -m pytest tests/python/ -v
```

Expected: no `RuntimeWarning` about an OpenEye version mismatch — the local install is 2026.1.0 and the floor is now `>=2026.1`.

- [ ] **Step 10: Commit**

`pyproject.toml` is one of the six pre-dirty files — it already carries the
user's Pyright configuration edits. Stage it by hunk; your only hunk is the
dependency floor at `:26`.

```bash
git add .github/workflows/build-wheels.yml README.md python/pyproject.toml
git add -p pyproject.toml
git diff --cached pyproject.toml
```

Expected: a single hunk changing `openeye-toolkits>=2025.2` to
`openeye-toolkits>=2026.1`, and nothing else. If the Pyright config appears,
`git restore --staged pyproject.toml` and redo the selection.

`python/pyproject.toml` is staged whole because it has no pre-existing user
edits; confirm that is still true before trusting it:

```bash
git diff --cached python/pyproject.toml
```

Expected: one hunk, the dependency floor.

```bash
git commit -m "build: require OpenEye 2026.1 and derive SDK tarball names from the version"
```

- [ ] **Step 11: Record the owner action**

The Windows job reads `vars.SDK_BUCKET`, `vars.SDK_WINDOWS`, and `vars.OPENEYE_VERSION` from GitHub repository variables, which cannot be read or written from the repository. **Surface this in the handoff:** the repository owner must update `vars.OPENEYE_VERSION` to `2026.1.0` and `vars.SDK_WINDOWS` to the matching Windows tarball name before the next tagged release, or the Windows wheel will be built against 2025.2.1. The assertion step from Step 4 makes that a build failure rather than a silent mis-build, but it cannot fix it.

---

## Phase G — Documentation and release (spec Section 6, sequencing step 6)

### Task 20: Document the breaks and cut the release

**Risk tier:** standard — user-facing documentation plus a version bump; `vrzn.toml` gains a location, which affects every future bump.

**Files:**
- Modify: `vrzn.toml`
- Modify: `README.md`
- Create: `CHANGELOG.md`
- Modify: version strings (via `vrzn`, never by hand)

**Interfaces:**
- Consumes: the reconciliation from Task 17 and the exception hierarchy from Task 7.
- Produces: version 0.3.0.

**The stale version string.** `swig/maptitude.i:1054` has `__version__ = "0.1.4"` inside the `%pythoncode` block. The C preprocessor defines at `:436-438` (`MAPTITUDE_VERSION_MAJOR/MINOR/PATCH`) *are* vrzn-managed and correct at 0.2.4, but this Python string is not in `vrzn.toml`, so it has been drifting since 0.1.4. Add it as a second `[[locations]]` entry for that file.

- [ ] **Step 1: Confirm the drift**

```bash
grep -n "__version__" swig/maptitude.i
grep -n "MAPTITUDE_VERSION" swig/maptitude.i
grep -n "maptitude.i" vrzn.toml
```

Expected: `__version__ = "0.1.4"` at `:1054`; the three `MAPTITUDE_VERSION_*` defines at `:436-438` reading 0/2/4; and exactly one `vrzn.toml` entry for `swig/maptitude.i`, of type `c-define`.

- [ ] **Step 2: Add the missing vrzn location**

In `vrzn.toml`, add a second entry for the same file. The key is `file`, not
`path` — every existing entry uses `file`, and the parser requires it. A `path`
key is silently not a location, so the SWIG `__version__` would stay unmanaged
and the release exit criterion would fail without any error:

```toml
[[locations]]
file = "swig/maptitude.i"
type = "python-dunder"
```

Append it at the end of the file, after the `test-version-assert` entry. The
existing `c-define` entry for `swig/maptitude.i` stays; a file may have two
locations, and here it needs both — the `MAPTITUDE_VERSION_*` defines at `:436-438`
are already managed, the `__version__ = "0.1.4"` string at `:1054` is not.

- [ ] **Step 3: Verify vrzn now sees both**

`vrzn` has exactly three subcommands — `bump`, `get`, `set`. There is no
`status`. Use `get`:

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn get
```

Expected: the output lists both `swig/maptitude.i` entries, with the `c-define`
one at `0.2.4` and the new `python-dunder` one at `0.1.4` — the drift this task
exists to fix. If the new entry does not appear at all, the key is wrong; check
that you wrote `file` and not `path`.

- [ ] **Step 4: Write the CHANGELOG**

Create `CHANGELOG.md`:

```markdown
# Changelog

All notable changes to this project are documented here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
This project is pre-1.0: breaking changes may land in a minor release.

## [0.3.0]

Foundation and safety. Every metric returns the same value it returned in
0.2.4, with the exceptions listed under Removed and Changed below.

### Removed

- **Non-orthorhombic unit cells are no longer supported.** `DensityCalculator`
  now raises `CellError` for monoclinic and triclinic cells. This is a
  capability regression, not a bug fix: those cells previously returned a
  value, but the structure-factor pipeline computes `1/d^2` as
  `(h/a)^2 + (k/b)^2 + (l/c)^2`, which is only correct for an orthorhombic
  lattice, so the returned value was wrong. General lattice support is planned;
  until then an exception is preferable to a plausible wrong answer.

### Added

- A typed exception hierarchy: `MaptitudeError` and its four subclasses
  `StructureError`, `GridError`, `SymOpError`, and `CellError`. Previously all
  three C++ exception types surfaced in Python as `ValueError`, so callers had
  to match on message text.
- `validate_cell()` rejects unit cells with non-positive or non-finite lengths,
  angles outside `(0, 180)` degrees, or a non-positive volume radicand.
- `QScoreOptions` setters reject invalid values. A non-positive radial step
  previously caused a non-terminating loop.
- A C++ test suite covering the metrics, the structure-factor pipeline, and
  real CCP4 map I/O, now run in CI on every push and pull request.

### Changed

- **Requires OpenEye Toolkits 2026.1 or later** (was 2025.2).
- `coverage(sigma=...)` defaults to `None` rather than `1.0`, meaning "use the
  value carried by `options`". Passing `sigma=1.0` explicitly was previously
  indistinguishable from omitting it, so an explicit `1.0` was silently
  discarded whenever `options` carried a different sigma and the options value
  set the threshold instead. **This changes returned scores for that call
  shape**: the explicit argument now wins. Calls that pass only one of the two
  are unaffected.
- `combine_maps` and `diff_to_calc` require exactly matching grid geometry --
  dimensions, origin, and spacing -- via `OEGridSameGeometry`. Grids that
  differed only in origin were previously combined element-wise, mixing
  densities from different points in space. Spacing comparison is now exact
  rather than within `1e-6`.
- `wrap_and_pad_grid` raises `StructureError` when the molecule contains no
  heavy atoms. Its `nullptr` return now means only "no padding was needed".
- `rscc`, `rsr`, and `coverage` no longer mutate the options object passed to
  them.

### Fixed

- A cross-allocator double free in the grid return path: the SWIG wrapper
  deleted an object allocated inside the OpenEye shared library and swapped in
  its own pointer, so each runtime freed the other's memory.
- The atom-mask argument is type-checked before its `this` pointer is cast
  across the SWIG runtime boundary. A wrong-typed mask previously crashed the
  interpreter.
- FFTW buffers and plans in `DensityCalculator::Calculate` are managed with
  RAII, so an exception mid-pipeline no longer leaks them. Plan creation and
  destruction are serialized: the FFTW planner is not thread-safe.
- Undefined behavior in the symmetry-operator parser: `std::isdigit` was called
  with a possibly-negative `char`. Repeated axes within one component
  (`"x+x,y,z"`) are now rejected.
```

Replace `[0.3.0]` with the version `vrzn` actually produces in Step 7 if it differs. Do not add a release date unless the project's convention includes one — check whether any other file carries dated release notes.

- [ ] **Step 5: Add the exception taxonomy to the README**

`README.md` has no exceptions section. Add one after the Configuration Reference tables (which end around `:250`) and before References:

```markdown
## Exceptions

All *domain* exceptions raised by maptitude derive from `MaptitudeError`, so a
single `except maptitude.MaptitudeError` catches every failure that describes
your input. Option setters validate separately and raise `RuntimeError` -- see
the note below the table.

| Exception | Raised when |
| --- | --- |
| `MaptitudeError` | Base class. Never raised directly. |
| `StructureError` | The molecule is unsuitable: no heavy atoms, missing coordinates. |
| `GridError` | Grid geometry is wrong or a required grid is missing. |
| `SymOpError` | A symmetry-operator string cannot be parsed. |
| `CellError` | Unit-cell parameters are invalid or describe an unsupported lattice. |

```python
import maptitude

try:
    result = maptitude.rscc(mol, obs_grid, resolution=2.0, calc_grid=calc_grid)
except maptitude.GridError as exc:
    print(f"grid problem: {exc}")
except maptitude.MaptitudeError as exc:
    print(f"maptitude failed: {exc}")
```

Option-value errors -- an out-of-range `QScoreOptions` setting, for instance --
raise the standard library's `RuntimeError` rather than a maptitude type.
```

- [ ] **Step 6: Narrow the documented cell domain in the README**

Find every place the README implies general unit-cell support — the Quick Start `fc_density` example at `:43` and any `DensityCalculator` or `UnitCell` prose:

```bash
grep -n "UnitCell\|unit cell\|DensityCalculator\|fc_density\|triclinic\|monoclinic\|orthorhombic" README.md
```

Add a note wherever a cell is constructed:

```markdown
> **Orthorhombic cells only.** `DensityCalculator` and `fc_density` currently
> support orthorhombic unit cells (all angles 90 degrees). Monoclinic and
> triclinic cells raise `CellError`. General lattice support is planned.
```

Place it once, immediately after the first Quick Start example that builds a cell — not at every mention.

- [ ] **Step 7: Bump the version**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn bump minor -y
git status --short
```

Expected: 0.2.4 → 0.3.0, with `vrzn` modifying `pyproject.toml`, `python/pyproject.toml`, `python/maptitude/__init__.py` (two locations), `CMakeLists.txt`, `include/maptitude/maptitude.h`, `swig/maptitude.i` (**both** locations now), and `tests/python/test_maptitude.py`.

Verify the previously-drifting string moved:

```bash
grep -n "__version__" swig/maptitude.i
```

Expected: `__version__ = "0.3.0"`. **If it still says `0.1.4`, the `vrzn.toml` entry from Step 2 is wrong** — fix the entry, revert the bump (`git checkout -- .` is destructive; instead `vrzn set 0.2.4 -y` then re-bump), and try again.

- [ ] **Step 8: Verify the bump end to end**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
uv pip install --python .venv/bin/python -e . --no-build-isolation
.venv/bin/python -m pytest tests/python/ -v
.venv/bin/python -c "import maptitude; print(maptitude.__version__)"
```

Expected: `0.3.0`, everything green. `tests/python/test_maptitude.py::test_import` asserts the version string and is vrzn-managed, so it moves with the bump.

- [ ] **Step 9: Commit**

Two of the files `vrzn` touched, `pyproject.toml` and `CMakeLists.txt`, are
pre-dirty. Task 19 already committed the `pyproject.toml` dependency-floor hunk,
so what remains uncommitted there is the version string `vrzn` just wrote plus
the user's Pyright config; in `CMakeLists.txt` it is the version string plus the
user's `cmake_openeye` tag change. Stage those two by hunk, everything else
whole:

```bash
git add vrzn.toml CHANGELOG.md README.md python/pyproject.toml \
        python/maptitude/__init__.py include/maptitude/maptitude.h \
        swig/maptitude.i tests/python/test_maptitude.py
git add -p pyproject.toml
git add -p CMakeLists.txt
```

Accept only the `version = "0.3.0"` hunks. Then verify:

```bash
git diff --cached pyproject.toml
git diff --cached CMakeLists.txt
git status --short
```

Expected: each cached diff is a lone version-string change. `git status --short`
should still show `pyproject.toml`, `CMakeLists.txt`, `benchmarks/helpers.py`,
`tests/python/conftest.py`, and `tests/python/test_validation.py` as having
remaining unstaged changes — those are the user's, and they must survive this
commit. If a Pyright or `cmake_openeye` hunk got staged,
`git restore --staged <file>` and redo the selection.

```bash
git commit -m "docs: add changelog and exception reference; release 0.3.0"
```

- [ ] **Step 10: Final whole-phase verification**

```bash
rm -rf build-final
cmake -S . -B build-final -DCMAKE_BUILD_TYPE=Release -DMAPTITUDE_BUILD_TESTS=ON \
  -DOPENEYE_ROOT="${OPENEYE_ROOT}" -DMAPTITUDE_BUILD_PYTHON=OFF
cmake --build build-final -j
ctest --test-dir build-final --output-on-failure
uv pip install --python .venv/bin/python -e . --no-build-isolation --force-reinstall
.venv/bin/python -m pytest tests/python/ -v
rm -rf build-final
```

Expected: a clean Release build with the full suite green, and the Python suite green. Report the actual counts. Do not push — the user asks for pushes explicitly.

---

## Exit Criteria

Phase 1 is complete when all of the following hold. Verify each; do not infer any from another. Each maps to one of the nine criteria in spec Section 7.

**Build (spec criterion 1)**
- [ ] `cmake --preset debug` configures from a fresh checkout on a machine with `OPENEYE_ROOT` pointing at 2026.1.0, with no absolute paths in the committed `CMakePresets.json` and no manual `CMakeCache.txt` deletion.
- [ ] The full C++ suite passes from a clean Release build (`ctest --output-on-failure`).
- [ ] The Python suite passes from a clean editable install.

**CI (spec criteria 2 and 3)**
- [ ] `.github/workflows/cpp-tests.yml` runs `ctest` on Linux on push and pull request, and the run is green on `master`. Verify by looking at an actual completed run, not by reading the YAML.
- [ ] The CI version-assertion step passes: both the extracted C++ SDK and the installed `openeye-toolkits` package report a version beginning `2026.1`, and a built wheel's `_build_info.OPENEYE_BUILD_VERSION` agrees.
- [ ] `grep -rn "2025\.2" .github/ CMakePresets.json pyproject.toml python/pyproject.toml scripts/ README.md CMakeLists.txt` finds no match.

**Neutrality and tests (spec criteria 4 and 5)**
- [ ] `tests/cpp/pin_values.h` regenerated from the post-fix binary is identical to the committed file, apart from the removed `FC_MONOCLINIC_*` entries (Task 17).
- [ ] Tier 1 analytic properties pass for all five metrics (RSCC, RSR, Q-score, EDIAm, Coverage), asserting the properties tabulated in spec Section 3.1.
- [ ] A real CCP4 map is read with `OESystem::OEReadGrid` and scored, as a C++ test.

**Binding-layer safety (spec criterion 6)**
- [ ] A wrong-typed atom mask raises `TypeError` instead of crashing the interpreter.
- [ ] No reachable path in `swig/maptitude.i` calls `_maptitude_extract_swig_ptr` without an `isinstance` check first. Verify by reading every call site: `grep -n "_maptitude_extract_swig_ptr" swig/maptitude.i` and checking each one.
- [ ] `_maptitude_wrap_as_oe_grid` no longer `delete`s a pointer it did not allocate, and the wrapped grid survives the wrapper going out of scope (Task 14's test).

**`fc_density` (spec criterion 7)**
- [ ] `sed 's://.*::' src/DensityCalculator.cpp | grep -c "fftw_free("` returns 1 (only the deleter), and the same with `fftw_destroy_plan(` returns 1. Comments are stripped first because the deleters' doc comments name both functions in prose.
- [ ] Every `fftw_malloc` / `fftw_alloc_*` result in `src/DensityCalculator.cpp` is null-checked before use, and every plan creation is null-checked. Verify by reading all nine allocation sites and all five plan sites.
- [ ] Concurrent `Calculate` from four threads produces the pinned value, ten runs in a row.

**Exceptions (spec criterion 8)**
- [ ] All five exception classes (`MaptitudeError`, `GridError`, `StructureError`, `SymOpError`, `CellError`) are importable from `maptitude`, correctly parented, and in `__all__`; a real `GridError` thrown from C++ arrives in Python as `maptitude.GridError`.

**Release (spec criterion 9)**
- [ ] `README.md` documents the exception taxonomy and states that only orthorhombic cells are supported.
- [ ] `CHANGELOG.md` exists and records the non-orthorhombic rejection as a capability regression.
- [ ] The version is `0.3.0` and every `vrzn`-managed location agrees, including `swig/maptitude.i`'s `__version__` (stale at `0.1.4` before Task 20).

**Not in Phase 1.** Spec Section 1.3 lists these as explicitly out of scope and says they are "not to be addressed opportunistically." If a task's work brushes against one, note it and move on.

- All nine correctness bugs from the audit, including the unimplemented `AtomRadius::ADAPTIVE` branch in the RSCC switch (`src/Metric.cpp:140-147`) and the matching `_radius_map` entry in the `rscc` Python wrapper. Those two must be fixed together in the correctness phase; adding the map entry alone would return a `BINNED` number labeled `adaptive`.
- The consolidation refactor of the duplicated scoring logic.
- Real non-orthogonal cell support via `OESkewGrid` (Phase 4).
- The interpolation, normalization, and masking substitutions: `OEQuadraticInterpolationAndDerivatives`, `OESigmaNormalizeGrid`, `OEMaskGridByCoordsAndRadii` (Phase 3). Task 6 uses `OEReadGrid` for a test fixture only.
- Map I/O as public API surface (Phase 2). `tests/python/conftest.py:11-15` inserting `benchmarks/` onto `sys.path` to borrow map readers stays exactly as it is.
- All performance work, including the arithmetic-operator substitutions in Phase 2.
- All new metrics.

The spec's one-line test for a scope breach: **if Phase 1 makes a metric more accurate, something has gone wrong.**
