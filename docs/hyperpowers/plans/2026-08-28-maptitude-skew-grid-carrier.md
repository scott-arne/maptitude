# Maptitude Skew-Grid Carrier Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Spec:** `docs/hyperpowers/specs/2026-08-28-maptitude-skew-grid-carrier-design.md` — binding authority. Where this plan and the spec disagree, the spec governs; raise the conflict rather than silently picking one.

**Goal:** Replace `OESystem::OEScalarGrid` with `OESystem::OESkewGrid` as maptitude's grid carrier throughout the library, its bindings and its tests, so that anisotropic crystallographic sampling (different node intervals on the three cell axes) is represented exactly instead of being collapsed onto one scalar spacing.

**Architecture:** `OESkewGrid` carries a unit cell and per-axis sampling but exposes almost none of the convenience API `OEScalarGrid` did — no `GetXMin`, no `IsInGrid`, no `operator[]`, no interpolation entry point. Maptitude therefore derives a per-axis `GridParams` once from the carrier (by walking the far node of each axis with `ElementToSpatialCoord`) and reimplements the five things it used to borrow: node origin, bounding box, fractional index, containment, and trilinear interpolation. Everything else in the library reads geometry through `GridParams` and values through a hoisted `GetValues()` pointer.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1.0, CMake + scikit-build-core, SWIG 4.5.0, FFTW3, GoogleTest v1.15.2, pytest, `gemmi` (new dev-only dependency for a validation control).

## Global Constraints

> **Controller: this section must be delivered with every task brief.** `scripts/task-brief` slices from one `## Task N` heading to the next, so a brief contains its task and nothing else — no Global Constraints and, for Tasks 1-6, no Exit Criteria. Several tasks cite this section by reference rather than restating it (the attribution set, the SWIG mismatch table, the marker convention), and a subagent that never received it will read those citations as pointing at nothing. Hand it over as a file alongside the brief rather than pasting it. Task 7's brief is the one exception: it runs to end-of-file, so it already carries the Exit Criteria.

- **OpenEye version:** 2026.1.0 everywhere. Header root on this machine: `/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal`.
- **Compatibility budget:** free rein, pre-1.0. Break public signatures, delete types, raise on previously-silent inputs, shift scores. **No shims, no deprecation layers, no dual code paths.** One carrier at a time, never both.
- **Version and changelog:** the phase ends with `vrzn bump minor -y` and a CHANGELOG entry. Do not hand-edit version strings; `vrzn` owns them.
- **`GetSpacing()` must not be called** on a skew grid anywhere in `src/` or `include/`. It returns a single scalar and is exactly the defect this phase removes. Exit criterion 7 greps for it.
- **`AsRegularGrid()` must not be called** anywhere in `src/`, `include/` or `swig/`. It is a trap: it silently succeeds only for grids that happen to be isotropic. Exit criterion 8 greps for it.
- **`OESkewGrid(const OEScalarGrid&)` and `operator=(const OEScalarGrid&)` are non-explicit** (`oegrid/skewgrid.h:38,44`). The compiler will therefore *not* catch a missed migration — it will silently deep-copy a grid at every call. Migration correctness rests on the grep sweep, not on the build.
- **`GetValues()` must be hoisted out of every loop.** Calling it inside a loop body re-enters the OpenEye shared library once per element. This is required, not stylistic.
- **Element linearization is x-fastest:** `el = iz * n_x * n_y + iy * n_x + ix`. `include/maptitude/Grid.h:43` currently documents "z-fastest"; that is wrong and Task 3 fixes it.
- **Naming:** C++ classes and methods `PascalCase`, constants and enums `CAPITAL_SNAKE_CASE`, variables `lower_snake_case`. Doxygen/RST-compatible comments. The free-function rule needs stating precisely, because "free function" covers two populations this repo names differently and a blanket reading of either half would force a rename this plan does not want:

  - **Free functions with external linkage — the ones declared in `include/maptitude/*.h` — are `lower_snake_case`.** Most are also re-declared in `swig/maptitude.i`, but that is a consequence of sitting on the public Python surface, not part of the test: `interpolate_density_at` has external linkage and is deliberately **not** exposed through SWIG. Every new one in this plan obeys it: `get_grid_params`, `get_unit_cell`, `grid_contains`, `same_grid_geometry`, `interpolate_density_at`. So do the existing ones it moves: `grid_to_vector`, `vector_to_grid`, `interpolate_density`, `scale_map`, `combine_maps`, `diff_to_calc`, `wrap_and_pad_grid`.
  - **Internal-linkage helpers inside a `src/*.cpp` — `static`, or in that file's anonymous namespace — are `PascalCase` at HEAD by 19 to 5.** The nineteen are `RequireOrthorhombic`, `BuildSolventMask`, `InterpolateUCToGrid`, `FftwPlannerMutex`, `MakePlan3d`, `DescribeGeometry`, `DescribeUnusableStep`, `DescribeUnusableRadius`, `DescribeUnusableShellCount`, `DescribeUnusableSweep`, `RequireUsableSweep`, `GetAtomCoords`, `PrepareStructure`, `CollectAtomsByResidue`, `RequireSomeAtomCanSweep`, `ParseNumber`, `ParseComponent`, `BuildOrthogonalizationMatrix`, `BuildDeorthogonalizationMatrix`. The five exceptions are all in `src/Metric.cpp` — `compute_map_stats`, `get_map_normalization`, `scoring_radius`, `rscc_atom_radius`, `rsr_atom_radius`. **Follow the majority**: this plan's four new internal helpers are `PascalCase` on purpose — `ReadNodeCoord` (Task 1), `ContainsFractionalIndex` (Task 1) and `InterpolateDensityPeriodicAt` (Task 3), all in `src/Grid.cpp`'s anonymous namespace, and `RequireSetter` in `src/GridOps.cpp` — and `DescribeGeometry` already exists at `src/GridOps.cpp:17`, where this plan changes the parameter type, not the name. Do not "correct" the four new helpers or `DescribeGeometry`, and do not touch the five `src/Metric.cpp` exceptions either; renaming pre-existing internal helpers is outside this phase. **The two halves of this rule are decided by linkage, not by the suffix.** `interpolate_density_at` is `lower_snake_case` because it is declared in `include/maptitude/Grid.h`, which gives it external linkage — SWIG never re-declares it, and that changes nothing; `InterpolateDensityPeriodicAt` sits one screen away in the same `.cpp` and is `PascalCase` because it is declared nowhere but that anonymous namespace. Matching the neighbour's spelling instead of checking its linkage is how this rule gets broken.
  - **File-static helpers under `tests/cpp` are `PascalCase`**, matching what is there: `MakeTestGrid`, `MakeShiftedGrid`, `MakeTwoCarbonMol`, `ObsGrid`, `CalcGrid`, `Summarize`, `ExpectPinned`, `TestMapPath`, `Emit`. The new test helpers this plan writes — `UnitGridParams`, `ElementNumberValues`, `GuardFieldValue`, `MakeGuardScalarGrid`, `MakeSkewGrid` — follow it.
- **Comments justify themselves.** Explain why, not what. No emojis anywhere. No attribution lines, no text implying AI assistance, no `Co-Authored-By`.
- **Branch:** `master` is the default branch. Do not push. Do not commit this plan or the spec.
- **The ruff-on-edit hook is advisory.** Do not run `ruff --fix`, do not run a formatter, and do not act on pre-existing findings in files you did not otherwise need to change.

### Build and test commands

```bash
cmake --preset local-debug                                # configure; re-run after any CMakeLists.txt change
cmake --build build-debug -j                              # build
ctest --test-dir build-debug --output-on-failure          # C++ suite; 239/239 at HEAD
.venv/bin/python -m pytest tests/python -q                # Python suite; 114 passed at HEAD
```

**239 is the HEAD baseline, not a target.** `tests/cpp/CMakeLists.txt:47` uses `gtest_discover_tests`, so every `TEST(...)` block is one ctest entry and the total moves the moment a task adds one — Task 1 alone adds eight. **Check the failure count at a task boundary, never a particular total.** Any task whose work changes the count records the new one in its report:

```bash
ctest --test-dir build-debug -N | /usr/bin/tail -1        # "Total Tests: N"
```

alongside the delta and what caused it. Task 7 checks the final total against that chain of reports; it is not written down here, because a number written here would be stale before Task 2 starts.

### The red window: Tasks 3 through 6 do not end green

That failure count is `0` at the end of Tasks 1, 2 and 7 and **at no boundary in between**. This is the phase's design, not a tolerated defect, and it exists because `tests/cpp/pin_values.h` is generated and this plan regenerates it exactly once, in Task 7 Step 5. Task 3 moves the trilinear kernel into maptitude, which shifts every characterization pin that reads through `interpolate_density`; those tests then stay red until the regeneration.

The window is bookkept by two lists, and every task inside it owes the next one an accurate copy:

- **Task 3 Step 12** records `PIN-RED (Task 3)` — the names its work leaves failing.
- **Task 4 Step 11** records `PIN-RED (Task 4)` — the names *it* adds, computed as the difference against Task 3's list, because the `ctest` block it sees is a superset.
- **Tasks 5 and 6 do not run `ctest` at all.** Their surfaces are `swig/`, `*.py`, `README.md` and `pyproject.toml`; they inherit the union and leave it untouched.
- **Task 7 Step 4** requires the red set it finds to equal that union exactly, before Step 5 regenerates anything.

**Inside the window, a red C++ test that is not in a recorded `PIN-RED` block is a defect, not a pending repin.** Fix it in the task that turned it red; adding it to a list makes Task 7's set-equality check pass while hiding the thing the check exists to catch.

The Python suite is on a different schedule and is never in this window. Tasks 3 and 4 forbid running it at all — `swig/maptitude.i` still declares scalar-carrier returns against C++ that has stopped producing them, so a rebuilt extension is undefined behavior rather than a readable failure (Task 3 Step 13). From Task 5 Step 9 onward `pytest tests/python` is green outright, and a red Python test anywhere after that is a defect in Task 5 or Task 6.

**`cmake --build` does NOT make C++/SWIG changes visible to `.venv/bin/python`.** The editable install resolves `maptitude` through a meta-path finder to the wheel copy in `.venv/lib/python3.11/site-packages/maptitude/`, and it is configured with `rebuild=False`. Before quoting *any* pytest result for a C++, header or SWIG change:

```bash
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
```

A stale extension produces a false pass as readily as a false failure. `ctest` is trustworthy on its own — it links the C++ library directly.

**The rebuild has a side effect that must be undone.** `python/maptitude/maptitude.py` is SWIG-generated into the source tree and tracked by git. `cmake --build build-debug` writes it with `/opt/homebrew/bin/swig` (4.5.0); `rebuild()` writes it with `.venv/bin/swig` (4.4.1), rewriting the whole file. After any `rebuild()`:

```bash
touch swig/maptitude.i && cmake --build build-debug -j
```

then confirm line 2 of `python/maptitude/maptitude.py` reads `# Version 4.5.0`.

**CMake's SWIG dependency scan misses headers under `include/maptitude/`.** `--target maptitude_python_swig_compilation` will print `Built target` without regenerating `build-debug/swig/maptitudePYTHON_wrap.cxx`. Force it with `touch swig/maptitude.i`.

### `python/maptitude/maptitude.py` is a build output that git tracks

`swig/CMakeLists.txt:7` sets `PYTHON_OUTPUT_DIR ${CMAKE_SOURCE_DIR}/python/maptitude`, so SWIG writes the proxy straight into the source tree. `MAPTITUDE_BUILD_PYTHON` defaults `ON` (`CMakeLists.txt:16`), so every configuration builds the wrapper, and any task that edits `swig/maptitude.i` will find `python/maptitude/maptitude.py` modified afterwards.

**Rule: the task that edits `swig/maptitude.i` commits the regenerated proxy in the same commit.** Before each such commit:

```bash
git status --short python/maptitude/maptitude.py
/usr/bin/sed -n '2p' python/maptitude/maptitude.py    # must read: # Version 4.5.0
```

If it is modified, `git add` it. If line 2 reads `# Version 4.4.1` a `rebuild()` wrote it — run `touch swig/maptitude.i && cmake --build build-debug -j` and check again before committing. Leaving it dirty pushes the diff onto whichever later task next stages broadly, where it carries no attribution.

### Which SWIG/C++ mismatches the compiler catches, and which it does not

Tasks 1, 3 and 4 change C++ signatures that `swig/maptitude.i` re-declares independently. Whether the mismatch breaks the build depends on the declaration's *form*, and the pattern is not the intuitive one. Measured by compiling the four generated shapes against the real 2026.1.0 headers:

| `.i` declaration form | C++ after migration | Build |
|---|---|---|
| `const OEScalarGrid&` parameter | `const OESkewGrid&` | **compiles silently** — SWIG emits `f((OEScalarGrid const &)*a)` and the non-explicit converting constructor accepts it |
| `OEScalarGrid*` return | `OESkewGrid*` | **compiles silently** — SWIG's C-style cast on the return is a `reinterpret_cast` between sibling types |
| `OEScalarGrid&` non-const parameter | `OESkewGrid&` | **hard compile error** — a temporary cannot bind to a non-const reference |
| `const OEScalarGrid*` parameter | `const OESkewGrid*` | **hard compile error** — no conversion between unrelated pointer types |
| hand-declared struct field `spacing` | field deleted | **hard compile error** in the generated accessors |

`OESkewGrid` and `OEScalarGrid` are siblings (`skewgrid.h:29` — `OESkewGrid : public OEGridAbstractBase`), not base and derived, so the silent-return row is genuine undefined behavior once *exercised*. That is why Tasks 3 and 4 build the wrapper but forbid running it.

**Consequences for this plan.** Exactly five `.i` lines are *forced* before Task 5:

- **Task 1** — the hand-written `GridParams` body at `:761-769` (the `spacing` field).
- **Task 3** — `scale_map`'s `OESystem::OEScalarGrid&` at `:877`.
- **Task 4** — the two `const OESystem::OEScalarGrid* calc_grid` defaults at `:844` and `:852`.

Each of those tasks has a step for it. Everything else in the `.i` survives to Task 5 without complaint. **A green build at the end of Task 1, 3 or 4 is therefore not evidence that the SWIG surface is consistent** — only that no loud form is left. Task 5 closes the rest by inventory, not by the compiler.

### Every `swig/maptitude.i` line number in this plan is HEAD-relative, and the file shifts under you

Every `.i` line number quoted anywhere in this plan was measured at HEAD. Three tasks change the file's length before Task 5 finishes with it:

| Edit | Where | Net effect below it |
|---|---|---|
| Task 1 Step 6 replaces the nine-line `GridParams` with twenty lines (`GridParams` + `UnitCellParams`) | `:761-769` | **+11** |
| Task 3 Step 12 adds `class OESkewGrid;` to the forward-declaration block | `:147-151` | **+1** |
| Task 5 Step 2 adds `_maptitude_wrap_as_oe_skew_grid` beside the existing helper | after `:386` | **+ the new function's length** |
| Task 5 Step 5 deletes `_maptitude_wrap_as_oe_grid` and one type checker | `:291-386`, `:284` | **− roughly the same again** |

Tasks 3 and 4 change lines in place and shift nothing further on their own; the two forced `calc_grid` lines and `scale_map` move only because Task 1 pushed them down.

**Do not recompute the offsets. Address every `.i` edit by the text the step quotes, and read the line number as a bookmark for roughly where to look.** Chasing a derived line number through four length changes is how a subagent silently edits the wrong declaration — and, per the mismatch table above, most ways of getting an `.i` declaration wrong still compile. Each step below quotes the text it expects; if the line does not hold that text, search for the text. If the text appears more than once — the two `const OESystem::OEScalarGrid* calc_grid = nullptr,` defaults are identical — disambiguate by the surrounding signature, never by the number.

### The `OE-SCALARGRID-OK` marker convention

Any deliberate, retained `OEScalarGrid` use under `tests/cpp` carries this comment **on the same line as the token**:

```cpp
    OESystem::OEScalarGrid scalar(minmax, 1.0);  // OE-SCALARGRID-OK: <reason>
```

Write the marker in the same commit as the line. Task 7's audit is one command that must print nothing:

```bash
git grep -n OEScalarGrid -- 'tests/cpp/*' | /usr/bin/grep -v 'OE-SCALARGRID-OK'
```

At HEAD it prints 154 lines (no markers exist yet). Three deliberate *constructions* are expected by the end of this plan — §3.4's retained guard fixture, §5.3's padded-grid reproduction test, and Task 2's timing harness. Count constructions, not lines: because the marker is per-line, the guard alone accounts for several (the `MakeGuardScalarGrid` signature, the grid it builds, and each test that calls it). That set is expected, not exhaustive: any further deliberate construction is permitted on the same terms, and Task 7 lists every marked line with its reason for review.

**Two consequences that are easy to get wrong, because both audits are line-based greps and neither can read intent.**

*Under `tests/cpp`, a multi-line comment does not inherit the marker from its first line.* Every line holding the token needs its own, so a marked block must either keep the token on one line or repeat the marker:

```cpp
    // OE-SCALARGRID-OK: the timing comparison needs the scalar overload of
    // OEFloatGridLinearInterpolate, which is what this test measures against.
    OESystem::OEScalarGrid scalar;  // OE-SCALARGRID-OK: see above
```

The first comment line is safe only because it does not name the type; the second names `OEFloatGridLinearInterpolate`, not `OEScalarGrid`. Prefer that — say "the scalar overload" in prose and let the code line carry the token and the marker.

*Under `src/`, `include/` and `swig/`, there is no marker and no exemption.* Exit criterion 9 is `git grep -n OEScalarGrid -- src/ include/ swig/` printing **nothing**, and a grep cannot tell a live declaration from an explanatory comment. **No comment, docstring or Doxygen block in those three trees may spell `OEScalarGrid`** — not even to explain what the code replaced. Write "the scalar carrier", "the old extents-box constructor", "`GetXMin`/`GetXMax`" instead. This is not pedantry about wording: the value of exit criterion 9 is that it is mechanical, and one tolerated comment turns it into a judgement call that can hide a missed declaration. Several steps below write such comments, and each one names the replacement phrasing to use.

### The attribution set: every reason a pinned or characterized value is allowed to move

Spec §1.1 names seven deliberate corrections and admits "or the carrier switch itself"; one bug fix belongs beside them because it moves recorded values too. **Nine reasons, and no others.** Not all nine can move a *pin*: items 7, 8 and 9 all land inside `wrap_and_pad_grid` and `interpolate_density_periodic`, and **no pin-producing path reaches either function** — `tests/cpp/generate_pins.cpp` names neither one, directly or through anything it does call — so those three can only move assertions in `tests/cpp/test_grid_ops.cpp`. State it that way and no more broadly. "Nothing calls them" would be false: `interpolate_density_periodic_batch` calls `interpolate_density_periodic` at `src/Grid.cpp:101`, and both functions, plus `wrap_and_pad_grid`, are exported through `swig/maptitude.i`. The claim that carries the conclusion is about the pin generator's call graph alone. Each item below says which it moves; do not cite one of those three for a moved pin. Task 3 Step 12, Task 4 Step 11 and Task 7 Step 6 all attribute against this list — cite it by number rather than restating it, which is how the two lists in an earlier draft came to disagree with each other and with the spec. (Task 3 Step 12 names its four by number — 3, 7, 8 and 9 — and Task 4 Step 11 names 2, 4, 5 and 6. Those are citations, not a fourth and fifth list.)

1. **The carrier switch itself.** On an anisotropic map the scalar path applied one spacing to all three axes, resampling values onto a lattice the experiment never produced and drifting node positions along the coarser axes. Per-axis sampling removes both. Nothing here moves on the isotropic control (§1.1, §4.2).
2. **The narrowed in-grid domain.** `grid_contains` is a true fractional-index test where bounding-box `IsInGrid` was not, so the outer half-spacing shell is now outside. Six prechecks in `src/Metric.cpp` (§2.6.2).
3. **maptitude's own trilinear kernel, and the closed far face.** One change with two visible halves. `interpolate_density` now returns data at `f == n - 1` where OpenEye returned the caller's default (§3.2, §3.4); and the blend itself runs in `double` where `OEFloatGridLinearInterpolate` took `float` coordinates and returned a `float`, so **every** interpolated value moves at roughly 1e-7 relative — far above the pins' 1e-12 tolerance, and the reason Task 2's equivalence guard is written at 1e-5 rather than exactly. The second half fires on the isotropic control too; only the first half is confined to particular sampled points. Both land in **Task 3**, when the callee changes, not in Task 4, which only changes who calls it.
4. **The Q-score radial step**, taken from the smallest of the three node intervals rather than from one scalar spacing (§5.3).
5. **The per-axis FFT sampling counts**, derived as `n_i = round(edge_i / spacing_i)` (§5.3).
6. **The FFT sampling origin**, at the first node rather than the bounding-box edge — a half-spacing move (§2.6.1).
7. **`wrap_and_pad_grid`'s padding decision**, now tested against the node bounds, which raises both edges by half a spacing. No metric moves: `src/Metric.cpp` and `src/DensityCalculator.cpp` never reach the function (§2.6.1, exit criterion 10). Neither does any pin — `tests/cpp/generate_pins.cpp` never calls it, and the thirty `GRIDOPS_*` pins are all `scale_map`, `combine_maps` and `diff_to_calc`. Its exposure is the three `test_grid_ops.cpp` assertions listed in Task 3 Step 12, so this number names a *test* that moved, never a pin.
8. **Both wrap origins**, moved from the bounding-box edge to the node origin. The spec's §3.3 table gives this shift **two** C++ sites, not one, and they move in different tasks: `interpolate_density_periodic` at `src/Grid.cpp:77-79` (Task 3 Step 6; nine call sites in `tests/cpp/test_grid_ops.cpp`) and `wrap_and_pad_grid`'s padded rebuild at `src/GridOps.cpp:202-204` (Task 3 Step 9, sub-step **(e)** — spec `:408`, "same shift"). Unpinned, for the same reason as item 7, and here the reason covers both sites: `tests/cpp/generate_pins.cpp` calls neither `wrap_and_pad_grid` nor `interpolate_density_periodic`. So this number, like item 7, names a moved *test* rather than a moved pin — the nine `interpolate_density_periodic` call sites in `tests/cpp/test_grid_ops.cpp` (Task 3 Step 6) and the padded-grid assertions beside them. **A `GRIDOPS_*` pin that moved cannot be attributed here**; those thirty pins are `scale_map`, `combine_maps` and `diff_to_calc` and reach neither function, so one of them moving is unexplained by this item and falls under the report-and-stop rule. The Python copies of the padded rebuild get the same move in Task 5 Step 8, along with the `needs_pad` bounds beside them; nothing pins those either, so their check is the measured table in that step.
9. **`wrap_and_pad_grid`'s centroid arithmetic**, which aimed half a spacing off centre on every axis. A bug fix rather than one of the spec's seven corrections, listed because a value it moves still needs a name (Task 3 Step 9, sub-step **(b)**; `src/GridOps.cpp:140-142`). Unpinned like items 7 and 8, and for the same reason; the value it moves is `WrapAndPadGridShiftsCoordinates`, whose `EXPECT_NEAR(..., 0.5)` tolerance is exactly the shift. The Python copies of the same arithmetic get the same fix in Task 5 Step 8.

Item 2 and item 3's far-face half are the two that §4.2's shell-occupancy probe can attribute by bucket — `precheck.outer` and `interp.face` respectively. Everything else is attributed by what changed, because each moves its function's output wholesale rather than at particular sampled points; that includes item 3's other half, the double-precision blend, which moves every interpolated value at once and so has no bucket. **A pin that moved and matches none of the nine is a defect: report it and stop.** A Tier 1 analytic test that moves is likewise a defect and is never repinned — `tests/cpp/test_metric_analytic.cpp` asserts properties (a perfect-correlation RSCC of 1.0, a zero RSR on identical maps) that no carrier change may touch.

### macOS shell notes

`grep` and `cat` are shell functions here. Use `/usr/bin/grep`, `/usr/bin/sed`, `/usr/bin/head`, `/usr/bin/tail`, `/usr/bin/wc`, `/usr/bin/awk`, `/bin/ls`, `/bin/cp` by literal path. **`/usr/bin/cat` does not exist. `/usr/bin/cp` does not exist.** macOS `grep` has no `-P`. `git grep -c` counts matching *lines* per *file* — use `git grep -o … | /usr/bin/wc -l` to count occurrences.

---

## File Structure

### New files

| File | Responsibility |
|---|---|
| `tests/python/test_gemmi_control.py` | Task 6's independent index-correspondence control: reads the four real assets with both `gemmi` and OpenEye and asserts node-for-node agreement. |

### Modified files

| File | Change |
|---|---|
| `include/maptitude/Grid.h` | Forward-declare `OESkewGrid`; per-axis `GridParams`; new `UnitCellParams`; new `get_unit_cell`, `grid_node_origin`, `grid_bounds`, `grid_fractional_index`, `grid_contains`, `same_grid_geometry`, `interpolate_density_at`; all eight existing declarations move to `OESkewGrid`; fix the "z-fastest" docstring. |
| `include/maptitude/GridOps.h` | Forward-declare `OESkewGrid` instead of `OEScalarGrid`; all four signatures move; docstrings stop naming `OEGridSameGeometry`. |
| `src/Grid.cpp` | Rewrite `get_grid_params` as the axis-pure node walk with five ordered checks; add the six new public helpers and the interpolation core; add three internal helpers in the file's anonymous namespace — `ReadNodeCoord` and `ContainsFractionalIndex` (Task 1), `InterpolateDensityPeriodicAt` (Task 3); move the eight existing functions onto the carrier; remove `GetSpacing`, `GetXMin`, `IsInGrid`, `operator[]` and `OEFloatGridLinearInterpolate`. |
| `src/GridOps.cpp` | Move all four functions; `same_grid_geometry` replaces `OEGridSameGeometry` at `:41` and `:78`; fix the midpoint arithmetic at `:140-142`; move the padding test to node bounds; rebuild the padded grid per §5.3; hoist `gp`/`values` out of the fill loop. |
| `src/DensityCalculator.cpp` | Per-axis reads at `:225,234,243`; sampling counts from the cell edges with a 1e-3 tolerance at `:496-498`; FFT sampling origin from the node origin at `:675-681`; `grid_contains` + `interpolate_density_at` at `:821-825`; hoisted value pointer at `:835`. |
| `src/Metric.cpp` | Hoisted value pointers in the two stats loops and the two paired-read loops; `grid_contains` at the six prechecks; Q-score step uses the minimum of the three spacings at `:588` and `:657`. |
| `swig/maptitude.i` | `class OESkewGrid;` forward declaration; `DEFINE_OE_TYPE_CHECKER(oeskewgrid, …)`; typemap instantiations move; `_maptitude_wrap_as_oe_skew_grid` replaces `_maptitude_wrap_as_oe_grid` with a `same_grid_geometry`-based post-copy check; all re-declared signatures and docstrings move. |
| `python/maptitude/__init__.py` | The one `OEScalarGrid` reference moves. |
| `tests/cpp/CMakeLists.txt` | Add `MAPTITUDE_TEST_ASSET_DIR`; add `test_interpolation.cpp` to `maptitude_tests`. |
| `tests/cpp/fixtures.h`, `test_fixtures.cpp`, `grid_summary.h`, `test_grid_ops.cpp`, `test_grid_ops_characterization.cpp`, `test_grid_io.cpp` | Task 3's 62 lines, less the three in `test_input_validation.cpp`; plus Task 1's rejection suite. |
| `tests/cpp/generate_pins.cpp`, `test_metric_characterization.cpp`, `test_metric_analytic.cpp`, `test_density_calculator_characterization.cpp` | Task 4's 92 lines, less the thirteen in `test_input_validation.cpp`. |
| `tests/cpp/test_input_validation.cpp` | **Three tasks touch this file.** Task 1 adds the five-check rejection suite. Its sixteen existing `OEScalarGrid` lines then split 3 (Task 3, at `:850`, `:867`, `:870`) + 13 (Task 4, at `:536`, `:537`, `:588`, `:633`, `:634`, `:652`, `:653`, `:672`, `:689`, `:708`, `:725`, `:742`, `:777`). Each task migrates only its own lines and leaves the others in place. |
| `tests/cpp/pin_values.h` | Regenerated by Task 7. |
| `tests/python/*.py`, `benchmarks/*.py`, `tests/data/make_test_map.py`, `README.md` | Task 5's 90 lines plus the README. |
| `pyproject.toml:32-33` | Append `gemmi>=0.7.5` to the `dev` extra. |
| `CHANGELOG.md` | Task 7's entry. |

A new C++ test file, `tests/cpp/test_interpolation.cpp`, is created in Task 2 and registered in `tests/cpp/CMakeLists.txt`. It is listed here rather than in "New files" because its CMake registration is the modification that makes it exist.

---

## Task 1: Per-axis grid geometry on the skew carrier

**Risk tier:** standard — new public struct layout and a new validation contract consumed by every later task.

**Files:**
- Modify: `include/maptitude/Grid.h:15-40`
- Modify: `src/Grid.cpp:1-21`
- Modify: `src/DensityCalculator.cpp:225,234,243`
- Modify: `swig/maptitude.i:761-769` (the hand-declared `GridParams` only — see Step 6)
- Modify: `python/maptitude/maptitude.py` (regenerated by the build; committed, not hand-edited)
- Test: `tests/cpp/test_input_validation.cpp`

**Interfaces:**
- Consumes: nothing from earlier tasks.
- Produces:
  ```cpp
  struct GridParams {
      double x_origin; double y_origin; double z_origin;
      unsigned int x_dim; unsigned int y_dim; unsigned int z_dim;
      double x_spacing; double y_spacing; double z_spacing;
  };
  struct UnitCellParams { double a, b, c, alpha, beta, gamma; };

  GridParams get_grid_params(const OESystem::OESkewGrid& grid);
  UnitCellParams get_unit_cell(const OESystem::OESkewGrid& grid);
  void grid_node_origin(const GridParams& gp, double& x, double& y, double& z);
  void grid_bounds(const GridParams& gp,
                   double& xmin, double& ymin, double& zmin,
                   double& xmax, double& ymax, double& zmax);
  void grid_fractional_index(const GridParams& gp, double x, double y, double z,
                             double& fx, double& fy, double& fz);
  bool grid_contains(const GridParams& gp, double x, double y, double z);
  bool same_grid_geometry(const OESystem::OESkewGrid& lhs,
                          const OESystem::OESkewGrid& rhs,
                          double tol = 1e-6);
  ```
  All are declared in `namespace Maptitude` in `include/maptitude/Grid.h`.

  **Two of the six — `grid_bounds` and `grid_node_origin` — finish the phase with no caller anywhere in the tree, and that is correct.** Both are spec deliverables (spec `:341`, `:344`, and §5.1's Task 1 row at spec `:1562`), and spec `:435-436` says it outright for `grid_bounds`: "retained for the box semantics that `DescribeGeometry` and diagnostics want, but after this inventory no correctness path calls it." Everything that could have called them reads `gp.x_origin` and its siblings directly instead — the wrap anchor at Task 3 Step 6 and Step 9(e) — and `DescribeGeometry` takes its centre from `GetXMid()`, not from `grid_bounds`. Do not delete either as dead code, do not manufacture a caller, and do not read their absence from the migration steps as a step someone forgot.

  The other four are not in that position — each has a caller: `grid_fractional_index` from `grid_contains` (Step 5), `get_unit_cell` from `same_grid_geometry` (Step 5), `same_grid_geometry` from Step 2's three cases and from `combine_maps` and `diff_to_calc` in Task 3, and `grid_contains` from Task 4's metric prechecks and Task 5's Python containment sites. Only `same_grid_geometry` is covered directly by Step 2; the other three are exercised through their callers.

  Plus one **internal** helper that Task 2 also calls, so it must not be renamed
  or made `static` inside a narrower scope: `bool ContainsFractionalIndex(const
  GridParams&, double fx, double fy, double fz)`, in `src/Grid.cpp`'s anonymous
  namespace. It is not declared in any header and is not exposed to SWIG.

**Note on the scalar `spacing` field.** Removing it is compile-forced at exactly one external call site: `src/DensityCalculator.cpp:222` calls `get_grid_params` and reads `gp.spacing` at `:225`, `:234` and `:243`. Step 8 fixes those three lines. That is nominally §5.2 (Task 4) work, pulled forward because the build cannot be green without it.

**Note on `get_grid_params`'s parameter type.** After this task, `src/DensityCalculator.cpp:222` passes an `OEScalarGrid&` to a function taking `const OESkewGrid&`. Because the converting constructor is non-explicit this compiles and materializes one temporary skew grid per call to `InterpolateUCToGrid` — once per `Calculate`, not per element. That is acceptable and expected; Task 4 removes it. Do not "fix" it here.

- [ ] **Step 1: Confirm the measured constructions for derivation checks 2, 3 and 5**

Checks 1 and 4 have obvious constructions (`SetDim(4,4,1)`; a non-90-degree cell). Checks 2, 3 and 5 do not, so they were measured directly against OpenEye 2026.1.0 while this plan was written, by compiling a probe against the real headers. All three findings are recorded in the table below rather than left for you to find. Two of them you can reconfirm from Python with the command further down: checks 3 and 5 each have a construction, and the command builds both. Check 2 has none — its finding *is* that no construction reaches it — and the Python binding could not show you the boolean it turns on in any case, because SWIG maps the out-parameters onto a return tuple and discards the `bool`. Take check 2 from the table.

| Check | Construction | Measured result |
|---|---|---|
| 2 — `ElementToSpatialCoord` returns `false` | none found | `true` on every probed grid, including the two degenerate ones below and a default-constructed 1x1x1. **Unreachable**; declare it. |
| 3 — non-finite node coordinate | `SetDim(4,4,4)`, `SetUnitCell(0.0f, 4, 4, 90, 90, 90, 4, 4, 4)`, `SetMid(0,0,0)` | `ElementToSpatialCoord(0, ...)` returns `true` and yields `(nan, nan, nan)`. Reaches check 3 on the first component of the first read. |
| 5 — zero derived node interval | `SetDim(4,4,4)`, `SetUnitCell(1e-30f, 4, 4, 90, 90, 90, 4, 4, 4)`, `SetMid(0,0,0)` | node 0 is `(1.1485706413670821e-15, -1.5, -1.5)`, all finite; the far-x node is bit-identical to it, so the x span is exactly `0`. Reaches check 5 on axis x. |

Two orderings in that table matter and are why the a-edge is `1e-30f` and not `0.0f` for check 5:

- A `0.0f` a-edge produces `nan` coordinates, which reach **check 3**, not check 5. An earlier draft of this plan labelled that construction "check5 zero edge"; it is check 3.
- With `1e-30f` the off-axis leak on the y walk is `1.1485706413670821e-15`, four orders of magnitude under `MAX_OFF_AXIS_LEAK` (`1e-4`), so **check 4 does not pre-empt check 5**. Do not "simplify" the edge to a value that tilts the cell.

`SetMid(nan, ...)` and `SetMid(inf, ...)` are dead ends: OpenEye rejects them outright and the grid keeps its previous geometry. Do not spend time on them.

Confirm the two live constructions before writing the tests — one command, output pasted into the task report:

```bash
.venv/bin/python - <<'PY'
from openeye import oegrid

for label, a_edge in (("check3", 0.0), ("check5", 1e-30)):
    g = oegrid.OESkewGrid()
    g.SetDim(4, 4, 4)
    g.SetUnitCell(a_edge, 4.0, 4.0, 90.0, 90.0, 90.0, 4, 4, 4)
    g.SetMid(0.0, 0.0, 0.0)
    print(label, "el0:", g.ElementToSpatialCoord(0), "far-x:", g.ElementToSpatialCoord(3))
PY
```

Expected, verbatim:

```
check3 el0: (nan, nan, nan) far-x: (nan, nan, nan)
check5 el0: (1.148570641367082e-15, -1.5, -1.5) far-x: (1.148570641367082e-15, -1.5, -1.5)
```

Two things to read correctly before comparing:

- **No `True` appears, and none should.** SWIG maps the C++ signature `bool ElementToSpatialCoord(unsigned int, float&, float&, float&)` onto a coordinate tuple and discards the boolean, so **this command yields no check-2 evidence**. Check 2's "unreachable" verdict rests on the table's `none found` — a C++ probe compiled against the real headers found no construction that returns `false` — and Step 2 declares it on that basis. Do not treat the absence of a `True` here as a deviation.
- **`1.148570641367082e-15` and the table's `1.1485706413670821e-15` are the same double.** The table records what C++ `%.17g` printed; Python prints the shortest representation that round-trips. Compare the values, not the digit counts.

What the command does confirm is the geometry of the two live constructions: `check3` gives `nan` on every component, and `check5` gives a finite triple whose far-x node is identical to node 0 — the zero x span that reaches check 5.

**If the output differs, that is a spec deviation, not a routine outcome.** §5.1's Task 1 row sizes the rejection suite at four tests — checks 1, 3, 4 and 5 — with check 2 the only exclusion. Say so explicitly in the task report, quote the output, and expect review to look at it. Do **not** silently drop a test: declare the newly-unreachable check in `tests/cpp/test_input_validation.cpp` in the same three-bullet form Step 2 uses for check 2, then carry on.

- [ ] **Step 2: Write the failing rejection suite**

Append to `tests/cpp/test_input_validation.cpp`, verbatim. Change a fixture only if Step 1's confirmation output differed from the table.

```cpp
// ---- Per-axis grid geometry derivation (spec §2.2, §4.4) ----

namespace {

/// A skew grid with the given dimensions and an orthorhombic cell whose edges
/// give a 1.0 A node interval on every axis.
OESystem::OESkewGrid MakeSkewGrid(const unsigned int nx,
                                  const unsigned int ny,
                                  const unsigned int nz) {
    OESystem::OESkewGrid grid;
    EXPECT_TRUE(grid.SetDim(nx, ny, nz));
    EXPECT_TRUE(grid.SetUnitCell(static_cast<float>(nx), static_cast<float>(ny),
                                 static_cast<float>(nz), 90.0f, 90.0f, 90.0f,
                                 nx, ny, nz));
    EXPECT_TRUE(grid.SetMid(0.0f, 0.0f, 0.0f));
    return grid;
}

}  // namespace

TEST(GridParamsDerivation, RejectsAnAxisWithASingleNode) {
    // Check 1: one node on an axis leaves no interval to measure.
    const OESystem::OESkewGrid grid = MakeSkewGrid(4u, 4u, 1u);
    EXPECT_THROW(get_grid_params(grid), GridError);
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis z"), std::string::npos) << what;
        EXPECT_NE(what.find("1"), std::string::npos) << what;
    }
}

TEST(GridParamsDerivation, RejectsANonFiniteNodeCoordinate) {
    // Check 3: a zero a-edge makes the cell matrix singular, and every node
    // coordinate comes back NaN. ElementToSpatialCoord still reports success,
    // so the finiteness test is what catches this, not the return value.
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(4u, 4u, 4u));
    grid.SetUnitCell(0.0f, 4.0f, 4.0f, 90.0f, 90.0f, 90.0f, 4u, 4u, 4u);
    grid.SetMid(0.0f, 0.0f, 0.0f);

    // Assert the state the check needs, so a future toolkit that rejects the
    // degenerate cell fails here with a readable message rather than below.
    float x = 0.0f, y = 0.0f, z = 0.0f;
    ASSERT_TRUE(grid.ElementToSpatialCoord(0u, x, y, z));
    ASSERT_FALSE(std::isfinite(x));

    EXPECT_THROW(get_grid_params(grid), GridError);
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("non-finite"), std::string::npos) << what;
        EXPECT_NE(what.find("element 0"), std::string::npos) << what;
    }
}

TEST(GridParamsDerivation, RejectsAZeroDerivedNodeInterval) {
    // Check 5: a 1e-30 A a-edge is small enough that all four x nodes round to
    // the same float, so the x span is exactly zero -- but the coordinates stay
    // finite, so check 3 does not fire. The off-axis leak is ~1e-15, four orders
    // under the 1e-4 limit, so check 4 does not fire either.
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(4u, 4u, 4u));
    grid.SetUnitCell(1e-30f, 4.0f, 4.0f, 90.0f, 90.0f, 90.0f, 4u, 4u, 4u);
    grid.SetMid(0.0f, 0.0f, 0.0f);

    float x0 = 0.0f, y0 = 0.0f, z0 = 0.0f;
    float xf = 0.0f, yf = 0.0f, zf = 0.0f;
    ASSERT_TRUE(grid.ElementToSpatialCoord(0u, x0, y0, z0));
    ASSERT_TRUE(grid.ElementToSpatialCoord(3u, xf, yf, zf));
    ASSERT_TRUE(std::isfinite(x0));
    ASSERT_EQ(x0, xf) << "the x span must be exactly zero for this to reach check 5";

    EXPECT_THROW(get_grid_params(grid), GridError);
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis x"), std::string::npos) << what;
        EXPECT_NE(what.find("finite and positive"), std::string::npos) << what;
    }
}

// Derivation check 2 (ElementToSpatialCoord returning false) has no test.
//   - It is the only one of the five with no reachable public construction.
//   - Probed against OpenEye 2026.1.0: the call returned true on a default
//     1x1x1 grid, on a well-formed 4x4x4, and on both degenerate grids above --
//     including the one whose coordinates are all NaN. (Task 1 report.)
//   - The check stays in get_grid_params because a grid arriving from a reader
//     rather than from the setters, or a future toolkit release, could reach it.

TEST(GridParamsDerivation, RejectsANonAxisAlignedCell) {
    // Check 4: a 60-degree gamma tilts the b axis into x, so a per-axis
    // spacing cannot describe the sampling.
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(10u, 10u, 10u));
    ASSERT_TRUE(grid.SetUnitCell(10.0f, 10.0f, 10.0f, 90.0f, 90.0f, 60.0f,
                                 10u, 10u, 10u));
    ASSERT_TRUE(grid.SetMid(0.0f, 0.0f, 0.0f));
    EXPECT_THROW(get_grid_params(grid), CellError);
    try {
        get_grid_params(grid);
        FAIL() << "expected CellError";
    } catch (const CellError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis y"), std::string::npos) << what;
        EXPECT_NE(what.find("into x"), std::string::npos) << what;
    }
}

TEST(GridParamsDerivation, ReportsTheFirstFailingCheckNotTheLast) {
    // A default-constructed grid is 1x1x1, so it fails check 1 on every axis;
    // it would also fail check 5, because a zero span over zero intervals
    // derives a NaN spacing. The check-1 message is the one that must surface.
    const OESystem::OESkewGrid grid;
    try {
        get_grid_params(grid);
        FAIL() << "expected GridError";
    } catch (const GridError& err) {
        const std::string what = err.what();
        EXPECT_NE(what.find("axis x"), std::string::npos) << what;
        EXPECT_NE(what.find("at least 2 nodes"), std::string::npos) << what;
    }
}

TEST(SameGridGeometry, TrueForTwoGridsWithTheSameSampling) {
    const OESystem::OESkewGrid lhs = MakeSkewGrid(4u, 5u, 6u);
    const OESystem::OESkewGrid rhs = MakeSkewGrid(4u, 5u, 6u);
    EXPECT_TRUE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, FalseWhenADimensionDiffers) {
    const OESystem::OESkewGrid lhs = MakeSkewGrid(4u, 5u, 6u);
    const OESystem::OESkewGrid rhs = MakeSkewGrid(4u, 5u, 7u);
    EXPECT_FALSE(same_grid_geometry(lhs, rhs));
}

TEST(SameGridGeometry, ThrowsRatherThanReportingDifferentForAnUnderivableGrid) {
    // Both operands go through get_grid_params, so a grid whose geometry cannot
    // be derived is an error rather than a "these differ" answer. This is the
    // documented departure from OEGridSameGeometry, which returned false.
    const OESystem::OESkewGrid lhs = MakeSkewGrid(4u, 5u, 6u);
    const OESystem::OESkewGrid rhs;  // default-constructed: 1x1x1
    EXPECT_THROW(same_grid_geometry(lhs, rhs), GridError);
}
```

That is the whole rejection suite: eight tests covering checks 1, 3, 4 and 5, the check-ordering guarantee, and `same_grid_geometry`, plus the check-2 declaration exit criterion 14 requires.

Note that the check-3 and check-5 fixtures do **not** wrap `SetUnitCell` in `ASSERT_TRUE`. Their return values were not measured, and the tests do not depend on them: what they depend on is the state `ElementToSpatialCoord` reports afterwards, which the `ASSERT`s that follow pin directly. `SetDim` is asserted because a failure there would silently change which element index is the far-x node.

- [ ] **Step 3: Run the suite and confirm it fails to compile**

```bash
cmake --build build-debug -j 2>&1 | /usr/bin/tail -30
```

Expected: compile errors naming `get_grid_params` (no matching function for `OESkewGrid`) and `same_grid_geometry` (undeclared).

- [ ] **Step 4: Rewrite `GridParams` and declare the new API in `include/maptitude/Grid.h`**

Replace the forward-declaration block at `:15-17`:

```cpp
namespace OESystem {
class OEScalarGrid;
class OESkewGrid;
}
```

`OEScalarGrid` stays declared here: Tasks 2 and 3 still have functions taking it. Task 3 removes it.

Replace `GridParams` at `:21-32` and the `get_grid_params` declaration at `:34-40`:

```cpp
/**
 * @brief Parameters describing a grid's geometry.
 *
 * Spacing is per-axis: crystallographic maps commonly sample the three cell
 * edges at different intervals, and collapsing them to one scalar both
 * resamples the density and mispositions the nodes.
 */
struct GridParams {
    double x_origin;      ///< Cartesian x of element 0 (Angstroms)
    double y_origin;      ///< Cartesian y of element 0 (Angstroms)
    double z_origin;      ///< Cartesian z of element 0 (Angstroms)
    unsigned int x_dim;   ///< Number of grid nodes along x
    unsigned int y_dim;   ///< Number of grid nodes along y
    unsigned int z_dim;   ///< Number of grid nodes along z
    double x_spacing;     ///< Node interval along x (Angstroms)
    double y_spacing;     ///< Node interval along y (Angstroms)
    double z_spacing;     ///< Node interval along z (Angstroms)
};

/// Unit cell of a skew grid: a, b, c in Angstroms, alpha, beta, gamma in degrees.
struct UnitCellParams {
    double a;      ///< Cell edge a (Angstroms)
    double b;      ///< Cell edge b (Angstroms)
    double c;      ///< Cell edge c (Angstroms)
    double alpha;  ///< Angle between b and c (degrees)
    double beta;   ///< Angle between a and c (degrees)
    double gamma;  ///< Angle between a and b (degrees)
};

/**
 * @brief Derive per-axis geometry from a skew grid.
 *
 * OESkewGrid exposes no spacing getter that survives anisotropy, so the
 * intervals are measured: walk from element 0 to the far node of each axis
 * with ElementToSpatialCoord and divide by the interval count.
 *
 * @param grid Input grid.
 * @return GridParams describing the grid geometry.
 * @throws GridError If an axis has fewer than two nodes, a node has no spatial
 *         coordinate or a non-finite one, or a derived interval is not finite
 *         and positive.
 * @throws CellError If an axis leaks more than 1e-4 Angstroms into another
 *         axis over its full span, i.e. the sampling is not axis-aligned.
 */
GridParams get_grid_params(const OESystem::OESkewGrid& grid);

/**
 * @brief Read a skew grid's unit cell.
 *
 * @param grid Input grid.
 * @return The six cell parameters.
 * @throws CellError If the grid has no unit cell. Returning zeros would let a
 *         caller divide by an edge that was never set.
 */
UnitCellParams get_unit_cell(const OESystem::OESkewGrid& grid);

/// Cartesian position of the first node (element 0).
void grid_node_origin(const GridParams& gp, double& x, double& y, double& z);

/**
 * @brief Bounding-box corners, half a spacing outside the first and last nodes.
 *
 * This reproduces what the scalar carrier's GetXMin/GetXMax family returned. It is
 * for diagnostics and geometry descriptions only: it is deliberately NOT the
 * domain over which interpolate_density returns interpolated data. Use
 * grid_contains for that.
 */
void grid_bounds(const GridParams& gp,
                 double& xmin, double& ymin, double& zmin,
                 double& xmax, double& ymax, double& zmax);

/**
 * @brief Fractional node index along each axis.
 *
 * Values outside [0, n_i - 1] denote a point outside the grid.
 */
void grid_fractional_index(const GridParams& gp,
                           double x, double y, double z,
                           double& fx, double& fy, double& fz);

/**
 * @brief True when (x, y, z) lies within the node span on all three axes.
 *
 * That is the domain over which interpolate_density returns interpolated data.
 * It is narrower than the scalar carrier's IsInGrid, which admitted the
 * half-spacing shell outside the outermost nodes.
 */
bool grid_contains(const GridParams& gp, double x, double y, double z);

/**
 * @brief True when two grids describe the same sampling of the same region.
 *
 * Equal dims, per-axis spacing and node origin within @p tol Angstroms, and
 * equal unit-cell presence and parameters.
 *
 * Both operands go through get_grid_params, so a grid whose geometry cannot be
 * derived throws here where OEGridSameGeometry returned false.
 *
 * @throws GridError, CellError As get_grid_params, for either operand.
 */
bool same_grid_geometry(const OESystem::OESkewGrid& lhs,
                        const OESystem::OESkewGrid& rhs,
                        double tol = 1e-6);
```

- [ ] **Step 5: Implement the derivation and helpers in `src/Grid.cpp`**

Extend the include block at `:1-5`:

```cpp
#include "maptitude/Grid.h"
#include "maptitude/Error.h"

#include <oegrid.h>

#include <cmath>
#include <sstream>
#include <string>
```

`<oegrid.h>` is an umbrella header and already provides `OESkewGrid`; no new OpenEye include is needed here or in any other `.cpp` in this plan.

Replace `get_grid_params` at `:9-21` with:

```cpp
namespace {

/// Read one node's Cartesian coordinate, enforcing derivation checks 2 and 3.
/// @p axis names the axis whose walk needs this node, for the error text.
void ReadNodeCoord(const OESystem::OESkewGrid& grid, const unsigned int element,
                   const char* axis, double out[3]) {
    static const char* const COMPONENT[3] = {"x", "y", "z"};
    float f[3] = {0.0f, 0.0f, 0.0f};

    if (!grid.ElementToSpatialCoord(element, f[0], f[1], f[2])) {
        std::ostringstream message;
        message << "Grid element " << element << " (walking axis " << axis
                << ") has no spatial coordinate; the geometry cannot be derived";
        throw GridError(message.str());
    }

    for (int j = 0; j < 3; ++j) {
        if (!std::isfinite(f[j])) {
            std::ostringstream message;
            message << "Grid element " << element << " (walking axis " << axis
                    << ") has a non-finite " << COMPONENT[j] << " coordinate ("
                    << f[j] << "); the geometry cannot be derived";
            throw GridError(message.str());
        }
        out[j] = f[j];
    }
}

/// The containment predicate, taking an already-computed fractional index.
///
/// The spec requires `interpolate_density` to share `grid_contains`'s predicate
/// rather than restate it, so the prechecks and the interpolator cannot drift
/// apart. A direct call would not serve: `interpolate_density_at` (Task 2, same
/// translation unit) needs the fractional index itself for the blend, and
/// calling `grid_contains(gp, x, y, z)` would recompute `grid_fractional_index`
/// a second time in the hottest loop in the library. Taking the index instead
/// gives both callers one predicate and one index computation each.
///
/// Written positively: a NaN fractional index must report "outside", and a
/// negated range comparison would pass it.
bool ContainsFractionalIndex(const GridParams& gp,
                             const double fx, const double fy, const double fz) {
    return std::isfinite(fx) && std::isfinite(fy) && std::isfinite(fz) &&
           fx >= 0.0 && fx <= gp.x_dim - 1.0 &&
           fy >= 0.0 && fy <= gp.y_dim - 1.0 &&
           fz >= 0.0 && fz <= gp.z_dim - 1.0;
}

}  // namespace

GridParams get_grid_params(const OESystem::OESkewGrid& grid) {
    static const char* const AXIS[3] = {"x", "y", "z"};
    // Off-axis drift above this over an axis's full span means the sampling is
    // not axis-aligned, so no per-axis spacing describes it.
    constexpr double MAX_OFF_AXIS_LEAK = 1e-4;

    const unsigned int n[3] = {grid.GetXDim(), grid.GetYDim(), grid.GetZDim()};

    // Check 1 runs over all three axes before any walk, so a grid that fails
    // both check 1 and check 5 reports check 1.
    for (int i = 0; i < 3; ++i) {
        if (n[i] < 2) {
            std::ostringstream message;
            message << "Grid axis " << AXIS[i] << " has dimension " << n[i]
                    << "; deriving a node interval needs at least 2 nodes on every axis";
            throw GridError(message.str());
        }
    }

    // Elements linearize x-fastest: el = iz*nx*ny + iy*nx + ix.
    const unsigned int step[3] = {1u, n[0], n[0] * n[1]};

    double origin[3];
    ReadNodeCoord(grid, 0u, AXIS[0], origin);

    double spacing[3];
    for (int i = 0; i < 3; ++i) {
        double node[3];
        ReadNodeCoord(grid, (n[i] - 1u) * step[i], AXIS[i], node);

        for (int j = 0; j < 3; ++j) {
            if (j == i) continue;
            const double leak = std::abs(node[j] - origin[j]);
            if (leak > MAX_OFF_AXIS_LEAK) {
                std::ostringstream message;
                message << "Grid axis " << AXIS[i] << " leaks " << leak
                        << " A into " << AXIS[j] << " over its full span (limit "
                        << MAX_OFF_AXIS_LEAK << " A); maptitude requires axis-aligned sampling";
                throw CellError(message.str());
            }
        }

        // Averaging over every interval on the axis, rather than measuring one
        // adjacent step, divides ElementToSpatialCoord's float noise by n_i - 1.
        // On 1d26 that is the difference between 0.902082443 (single step) and
        // 0.902083317 (full walk) against a true 0.902083333.
        spacing[i] = (node[i] - origin[i]) / (n[i] - 1u);

        if (!std::isfinite(spacing[i]) || spacing[i] <= 0.0) {
            std::ostringstream message;
            message << "Grid axis " << AXIS[i] << " has a derived node interval of "
                    << spacing[i] << " A; the interval must be finite and positive";
            throw GridError(message.str());
        }
    }

    return GridParams{origin[0], origin[1], origin[2],
                      n[0],      n[1],      n[2],
                      spacing[0], spacing[1], spacing[2]};
}

UnitCellParams get_unit_cell(const OESystem::OESkewGrid& grid) {
    float a = 0.0f, b = 0.0f, c = 0.0f, alpha = 0.0f, beta = 0.0f, gamma = 0.0f;
    if (!grid.HasUnitCell() || !grid.GetUnitCell(a, b, c, alpha, beta, gamma)) {
        throw CellError("Grid has no unit cell; its cell parameters cannot be read");
    }
    return UnitCellParams{a, b, c, alpha, beta, gamma};
}

void grid_node_origin(const GridParams& gp, double& x, double& y, double& z) {
    x = gp.x_origin;
    y = gp.y_origin;
    z = gp.z_origin;
}

void grid_bounds(const GridParams& gp,
                 double& xmin, double& ymin, double& zmin,
                 double& xmax, double& ymax, double& zmax) {
    // The scalar carrier's box ran half a spacing outside the first and last
    // nodes on each face: GetXMin() == GetXMid() - n_x*s_x/2 while element 0
    // sits at GetXMid() - (n_x-1)*s_x/2.
    xmin = gp.x_origin - gp.x_spacing / 2.0;
    ymin = gp.y_origin - gp.y_spacing / 2.0;
    zmin = gp.z_origin - gp.z_spacing / 2.0;
    xmax = gp.x_origin + (gp.x_dim - 0.5) * gp.x_spacing;
    ymax = gp.y_origin + (gp.y_dim - 0.5) * gp.y_spacing;
    zmax = gp.z_origin + (gp.z_dim - 0.5) * gp.z_spacing;
}

void grid_fractional_index(const GridParams& gp,
                           const double x, const double y, const double z,
                           double& fx, double& fy, double& fz) {
    fx = (x - gp.x_origin) / gp.x_spacing;
    fy = (y - gp.y_origin) / gp.y_spacing;
    fz = (z - gp.z_origin) / gp.z_spacing;
}

bool grid_contains(const GridParams& gp,
                   const double x, const double y, const double z) {
    double fx = 0.0, fy = 0.0, fz = 0.0;
    grid_fractional_index(gp, x, y, z, fx, fy, fz);
    return ContainsFractionalIndex(gp, fx, fy, fz);
}

bool same_grid_geometry(const OESystem::OESkewGrid& lhs,
                        const OESystem::OESkewGrid& rhs,
                        const double tol) {
    const GridParams a = get_grid_params(lhs);
    const GridParams b = get_grid_params(rhs);

    if (a.x_dim != b.x_dim || a.y_dim != b.y_dim || a.z_dim != b.z_dim) return false;
    if (std::abs(a.x_spacing - b.x_spacing) > tol) return false;
    if (std::abs(a.y_spacing - b.y_spacing) > tol) return false;
    if (std::abs(a.z_spacing - b.z_spacing) > tol) return false;
    if (std::abs(a.x_origin - b.x_origin) > tol) return false;
    if (std::abs(a.y_origin - b.y_origin) > tol) return false;
    if (std::abs(a.z_origin - b.z_origin) > tol) return false;

    if (lhs.HasUnitCell() != rhs.HasUnitCell()) return false;
    if (lhs.HasUnitCell()) {
        const UnitCellParams ca = get_unit_cell(lhs);
        const UnitCellParams cb = get_unit_cell(rhs);
        if (std::abs(ca.a - cb.a) > tol) return false;
        if (std::abs(ca.b - cb.b) > tol) return false;
        if (std::abs(ca.c - cb.c) > tol) return false;
        if (std::abs(ca.alpha - cb.alpha) > tol) return false;
        if (std::abs(ca.beta - cb.beta) > tol) return false;
        if (std::abs(ca.gamma - cb.gamma) > tol) return false;
    }
    return true;
}
```

- [ ] **Step 6: Add the test includes, and migrate the hand-declared `GridParams` in `swig/maptitude.i`**

At the top of `tests/cpp/test_input_validation.cpp`, ensure `#include "maptitude/Grid.h"`, `#include <oegrid.h>`, `#include <cmath>` and `#include <string>` are present. Add them if not — `std::isfinite` and `std::string` are both used by the tests above.

Then `swig/maptitude.i`. `MAPTITUDE_BUILD_PYTHON` defaults `ON`, so the wrapper is compiled by every build, and the `.i` re-declares `GridParams` by hand at `:761-769` — including the `double spacing;` field this task deletes. That field is one of the two forms the compiler *does* catch (see Global Constraints), so leaving it makes Step 7's build fail in the generated accessors and the task cannot finish. Replace `:761-769` with both structs:

```cpp
struct GridParams {
    double x_origin;
    double y_origin;
    double z_origin;
    unsigned int x_dim;
    unsigned int y_dim;
    unsigned int z_dim;
    double x_spacing;
    double y_spacing;
    double z_spacing;
};

struct UnitCellParams {
    double a;
    double b;
    double c;
    double alpha;
    double beta;
    double gamma;
};
```

That is the whole `.i` change this task makes. **Do not** declare `get_unit_cell` or any other new function here: their parameters are `const OESkewGrid&`, which needs the forward declaration, the type checker and the typemaps that Task 5 adds. Declaring them now generates a wrapper that compiles and misbehaves. `UnitCellParams` is safe alone because a plain struct needs no typemap; it is wrapped but unreachable until Task 5 declares the function returning it.

- [ ] **Step 7: Build**

```bash
cmake --build build-debug -j 2>&1 | /usr/bin/tail -30
```

Expected: `src/DensityCalculator.cpp` fails with "no member named 'spacing' in 'Maptitude::GridParams'" at `:225`, `:234` and `:243`. That is the compile-forced fix. Everything else should compile.

- [ ] **Step 8: Fix the three compile-forced reads in `src/DensityCalculator.cpp`**

At `:225`, `:234`, `:243` inside `InterpolateUCToGrid`, the loops step along one axis each. Replace with the matching per-axis interval:

```cpp
        const double z = gp.z_origin + iz * gp.z_spacing;
```
```cpp
            const double y = gp.y_origin + iy * gp.y_spacing;
```
```cpp
                const double x = gp.x_origin + ix * gp.x_spacing;
```

Change nothing else in that function.

- [ ] **Step 9: Build and run the full C++ suite**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: all previously-green tests still pass, plus the new `GridParamsDerivation` and `SameGridGeometry` cases. Any test that moves is a finding — report it, do not repin.

- [ ] **Step 10: Commit**

The `.i` edit regenerated `python/maptitude/maptitude.py`. Confirm it before staging:

```bash
/usr/bin/sed -n '2p' python/maptitude/maptitude.py    # must read: # Version 4.5.0
git status --short
```

```bash
git add include/maptitude/Grid.h src/Grid.cpp src/DensityCalculator.cpp tests/cpp/test_input_validation.cpp swig/maptitude.i python/maptitude/maptitude.py
git commit -m "feat: derive per-axis grid geometry from the skew carrier"
```

`git status` must be clean afterwards. Anything left over belongs to this task and needs an explanation in the report, not a later task's commit.

---

## Task 2: The trilinear interpolation core

**Risk tier:** standard — new numerical kernel plus the reference data every later equivalence check reads.

**Files:**
- Modify: `include/maptitude/Grid.h` (one declaration)
- Modify: `src/Grid.cpp` (one function)
- Modify: `tests/cpp/CMakeLists.txt:11-30`
- Create: `tests/cpp/test_interpolation.cpp`
- Modify: `tests/cpp/test_grid_ops.cpp` (append the guard, `GUARD_SAMPLES`, the three far-face divergence tests, and Step 7's disabled timing test)

**Interfaces:**
- Consumes: `GridParams`, `get_grid_params`, `grid_fractional_index`, `grid_contains` from Task 1, and Task 1's internal `ContainsFractionalIndex` in `src/Grid.cpp`'s anonymous namespace. That last one is the spec's shared-predicate requirement (§2.6.2): `interpolate_density_at` calls it rather than restating the finite-and-in-range test, so the containment prechecks and the interpolator cannot drift apart. Do not inline a second copy, and do not call `grid_contains(gp, x, y, z)` instead — that would recompute `grid_fractional_index` per point in the batch loops. (The spec's sentence says "the eight prechecks"; that number is a slip. Its own enumeration at spec `:443` lists **six** `src/Metric.cpp` sites — `:328`, `:414`, `:520`, `:635`, `:851`, `:947` — and spec `:73`, `:489` and `:1280` all say six. With `src/DensityCalculator.cpp:821-825` there are seven C++ call sites of `grid_contains` in the phase, not eight. Six is the number this plan uses for the `src/Metric.cpp` group throughout; do not propagate the eight.)
- Produces:
  ```cpp
  double interpolate_density_at(const GridParams& gp, const float* values,
                                double x, double y, double z,
                                double default_value = 0.0);
  ```
  declared in `include/maptitude/Grid.h`, and, in `tests/cpp/test_grid_ops.cpp`:
  ```cpp
  struct GuardSample { double f[3]; double expected; };
  static constexpr GuardSample GUARD_SAMPLES[] = { /* filled in Step 8 */ };
  ```

**This task changes no existing signature.** Nothing in `src/` calls `interpolate_density_at` yet. That is deliberate: flipping a signature now would materialize an `OESkewGrid` temporary at every call site the compiler silently converts, and the real assets would spend minutes in `memcpy`. Task 3 wires it up.

**Why the core takes `gp` and a raw `const float*` rather than a grid.** The five external `interpolate_density` callers sit in inner loops. Deriving `GridParams` per call would run four `ElementToSpatialCoord` virtual calls plus five validation checks per point; fetching `GetValues()` per call would re-enter the OpenEye shared library per point. Both are the same hazard §2.6.3 already mandates hoisting for. Callers derive once and pass in. `interpolate_density_at` is deliberately **not** added to `swig/maptitude.i` — a raw `const float*` has no sensible typemap, and SWIG re-declares signatures explicitly rather than `%include`-ing the headers, so nothing auto-exposes.

- [ ] **Step 1: Declare the core in `include/maptitude/Grid.h`**

Insert immediately after the `grid_contains` declaration:

```cpp
/**
 * @brief Trilinear interpolation at a Cartesian point, from derived geometry.
 *
 * The caller derives @p gp once and hoists @p values out of its loop. Both are
 * required: deriving geometry per point costs four ElementToSpatialCoord calls
 * and five validation checks, and calling OESkewGrid::GetValues per point
 * re-enters the OpenEye shared library on every element.
 *
 * The node span is closed on both ends. A point exactly on the far face
 * interpolates rather than falling out of the grid.
 *
 * @p gp must come from get_grid_params, and that is what makes the base-index
 * clamp safe: check 1 there rejects any axis with fewer than two nodes, so the
 * unsigned `n_i - 2` the clamp computes cannot wrap.
 *
 * @param gp Geometry from get_grid_params.
 * @param values The grid's value array, from OESkewGrid::GetValues().
 * @param x Cartesian x coordinate.
 * @param y Cartesian y coordinate.
 * @param z Cartesian z coordinate.
 * @param default_value Value returned for a point outside the node span, or
 *        for a non-finite coordinate.
 * @return Interpolated density value.
 */
double interpolate_density_at(const GridParams& gp, const float* values,
                              double x, double y, double z,
                              double default_value = 0.0);
```

- [ ] **Step 2: Write the failing boundary tests**

Create `tests/cpp/test_interpolation.cpp`:

```cpp
/// Tier 1: the trilinear core's domain and blend (spec §3.2).
///
/// The fixture is a 4x4x4 grid with unit spacing whose node origin is the
/// Cartesian origin, so a coordinate IS its fractional index. Values hold the
/// element number, which makes every expectation checkable by hand.
#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <vector>

#include "maptitude/Grid.h"

using namespace Maptitude;

namespace {

constexpr unsigned int N = 4u;
constexpr double OUTSIDE = -99.0;

GridParams UnitGridParams() {
    return GridParams{0.0, 0.0, 0.0, N, N, N, 1.0, 1.0, 1.0};
}

/// values[el] == el, with el = iz*N*N + iy*N + ix.
std::vector<float> ElementNumberValues() {
    std::vector<float> values(N * N * N);
    for (unsigned int i = 0; i < values.size(); ++i) {
        values[i] = static_cast<float>(i);
    }
    return values;
}

}  // namespace

TEST(InterpolateDensityAt, ReturnsTheNodeValueAtANode) {
    const GridParams gp = UnitGridParams();
    const std::vector<float> v = ElementNumberValues();
    // (ix, iy, iz) = (1, 2, 3) -> el = 3*16 + 2*4 + 1 = 57.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, 2.0, 3.0, OUTSIDE), 57.0);
}

TEST(InterpolateDensityAt, BlendsAlongEachAxisWithTheRightStride) {
    const GridParams gp = UnitGridParams();
    const std::vector<float> v = ElementNumberValues();
    // Element number is linear in the indices, so a half step along x adds 1/2,
    // along y adds 4/2, along z adds 16/2. A transposed stride moves all three.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.5, 0.0, 0.0, OUTSIDE), 0.5);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, 0.5, 0.0, OUTSIDE), 2.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, 0.0, 0.5, OUTSIDE), 8.0);
}

TEST(InterpolateDensityAt, InterpolatesOnTheClosedFarFace) {
    const GridParams gp = UnitGridParams();
    const std::vector<float> v = ElementNumberValues();
    // f == n - 1 exactly. OEFloatGridLinearInterpolate returned the default
    // here; the closed interval is a deliberate departure that moves metrics.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 3.0, 0.0, 0.0, OUTSIDE), 3.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 3.0, 3.0, 3.0, OUTSIDE), 63.0);
    // The face is closed, so a face-interior point bilinearly blends.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 3.0, 0.5, 0.5, OUTSIDE), 13.0);
}

TEST(InterpolateDensityAt, ReturnsTheDefaultOneUlpOutsideEachFace) {
    const GridParams gp = UnitGridParams();
    const std::vector<float> v = ElementNumberValues();
    const double just_over = std::nextafter(3.0, 4.0);
    const double just_under = std::nextafter(0.0, -1.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), just_over, 0.0, 0.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, just_over, 0.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, 0.0, just_over, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), just_under, 0.0, 0.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, just_under, 0.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, 0.0, just_under, OUTSIDE), OUTSIDE);
}

TEST(InterpolateDensityAt, ReturnsTheDefaultInTheOuterHalfSpacingShell) {
    const GridParams gp = UnitGridParams();
    const std::vector<float> v = ElementNumberValues();
    // The scalar carrier's IsInGrid admitted this shell -- the old box ran to
    // 3.5 on each face. The node span does not, so the domain narrows here.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 3.25, 1.0, 1.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), -0.25, 1.0, 1.0, OUTSIDE), OUTSIDE);
}

TEST(InterpolateDensityAt, ReturnsTheDefaultForANonFiniteCoordinate) {
    const GridParams gp = UnitGridParams();
    const std::vector<float> v = ElementNumberValues();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    // A NaN fractional index fails no range comparison, so ContainsFractionalIndex
    // needs its isfinite conjuncts as well as its range ones. The infinities would
    // be caught by the range test alone; the three NaN cases would not.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), nan, 1.0, 1.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, nan, 1.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, 1.0, nan, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), inf, 1.0, 1.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), -inf, 1.0, 1.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, inf, 1.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, -inf, 1.0, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, 1.0, inf, OUTSIDE), OUTSIDE);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, 1.0, -inf, OUTSIDE), OUTSIDE);
}

TEST(InterpolateDensityAt, MeasuresFromTheGridOriginNotFromZero) {
    // Every other case here sits on a zero origin, which cannot distinguish
    // (x - x_origin) / spacing from x / spacing. This one can: the whole grid
    // is translated, so world (0,0,0) falls outside it entirely.
    const GridParams gp{2.0, -3.0, 10.0, N, N, N, 1.0, 1.0, 1.0};
    const std::vector<float> v = ElementNumberValues();
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 2.0, -3.0, 10.0, OUTSIDE), 0.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 3.0, -3.0, 10.0, OUTSIDE), 1.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 2.0, -2.0, 10.0, OUTSIDE), 4.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 2.0, -3.0, 11.0, OUTSIDE), 16.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 2.5, -3.0, 10.0, OUTSIDE), 0.5);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, 0.0, 0.0, OUTSIDE), OUTSIDE);
}

TEST(InterpolateDensityAt, UsesThePerAxisSpacingIndependently) {
    const GridParams gp{0.0, 0.0, 0.0, N, N, N, 0.5, 1.0, 2.0};
    const std::vector<float> v = ElementNumberValues();
    // One full node step on each axis: 0.5 A in x, 1.0 A in y, 2.0 A in z.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.5, 0.0, 0.0, OUTSIDE), 1.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, 1.0, 0.0, OUTSIDE), 4.0);
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 0.0, 0.0, 2.0, OUTSIDE), 16.0);
    // A grid that collapsed the three spacings onto one would place these
    // elsewhere; 1.0 A along x is two node steps, not one.
    EXPECT_DOUBLE_EQ(interpolate_density_at(gp, v.data(), 1.0, 0.0, 0.0, OUTSIDE), 2.0);
}
```

- [ ] **Step 3: Register the new test file**

In `tests/cpp/CMakeLists.txt`, add `test_interpolation.cpp` to `maptitude_tests` after `test_grid_ops.cpp` (line 17), and add the asset-dir define — `tests/assets/mapq` is git-tracked but has no CMake define, and Step 7's timing harness needs one. Replace lines 29-30:

```cmake
target_compile_definitions(maptitude_tests
    PRIVATE
        MAPTITUDE_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../data"
        MAPTITUDE_TEST_ASSET_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../assets/mapq")
```

- [ ] **Step 4: Configure, build, confirm the tests fail**

```bash
cmake --preset local-debug
cmake --build build-debug -j 2>&1 | /usr/bin/tail -20
```

Expected: link or compile failure naming `interpolate_density_at`.

- [ ] **Step 5: Implement the core in `src/Grid.cpp`**

Add `#include <algorithm>` to the include block. Insert after `grid_contains`:

```cpp
double interpolate_density_at(const GridParams& gp, const float* values,
                              const double x, const double y, const double z,
                              const double default_value) {
    double f[3] = {0.0, 0.0, 0.0};
    grid_fractional_index(gp, x, y, z, f[0], f[1], f[2]);

    // Steps 2 and 3 of the algorithm, through the one predicate grid_contains
    // also calls, so the containment prechecks and the interpolator cannot drift
    // apart. Passing the index rather than the coordinate keeps this to one
    // grid_fractional_index per point in the batch loops.
    if (!ContainsFractionalIndex(gp, f[0], f[1], f[2])) {
        return default_value;
    }

    // Clamping the base index keeps a point exactly on the far face inside the
    // last cell with t == 1.0, rather than indexing one node past the end.
    const unsigned int n[3] = {gp.x_dim, gp.y_dim, gp.z_dim};
    unsigned int i0[3];
    double t[3];
    for (int i = 0; i < 3; ++i) {
        const double base = std::floor(f[i]);
        const double clamped = std::min(std::max(base, 0.0),
                                        static_cast<double>(n[i] - 2u));
        i0[i] = static_cast<unsigned int>(clamped);
        t[i] = f[i] - clamped;
    }

    const unsigned int stride_y = gp.x_dim;
    const unsigned int stride_z = gp.x_dim * gp.y_dim;
    const unsigned int base = i0[2] * stride_z + i0[1] * stride_y + i0[0];

    const double c000 = values[base];
    const double c100 = values[base + 1u];
    const double c010 = values[base + stride_y];
    const double c110 = values[base + stride_y + 1u];
    const double c001 = values[base + stride_z];
    const double c101 = values[base + stride_z + 1u];
    const double c011 = values[base + stride_z + stride_y];
    const double c111 = values[base + stride_z + stride_y + 1u];

    const double c00 = c000 * (1.0 - t[0]) + c100 * t[0];
    const double c10 = c010 * (1.0 - t[0]) + c110 * t[0];
    const double c01 = c001 * (1.0 - t[0]) + c101 * t[0];
    const double c11 = c011 * (1.0 - t[0]) + c111 * t[0];

    const double c0 = c00 * (1.0 - t[1]) + c10 * t[1];
    const double c1 = c01 * (1.0 - t[1]) + c11 * t[1];

    return c0 * (1.0 - t[2]) + c1 * t[2];
}
```

- [ ] **Step 6: Build and run the new tests**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure -R InterpolateDensityAt
```

Expected: all eight PASS.

- [ ] **Step 7: Measure the timing baseline on `1d26`**

§3.5 requires a before/after measurement, and no performance claim enters the CHANGELOG without one. Append to `tests/cpp/test_grid_ops.cpp`:

```cpp
// Disabled by default: it reads a 222 KB asset and runs millions of samples.
// Run with:
//   ./build-debug/tests/cpp/maptitude_tests \
//     --gtest_also_run_disabled_tests --gtest_filter=Interpolation*Timing*
TEST(InterpolationTiming, DISABLED_OpenEyeVersusMaptitudeOn1d26) {
    const std::string path = std::string(MAPTITUDE_TEST_ASSET_DIR) + "/1d26_2fofc.ccp4";

    // The OpenEye arm of the timing comparison needs the scalar overload of
    // OEFloatGridLinearInterpolate, which is what this test measures against.
    OESystem::OEScalarGrid scalar;  // OE-SCALARGRID-OK: the OpenEye arm of the comparison
    ASSERT_TRUE(OESystem::OEReadGrid(path, scalar)) << "failed to read " << path;
    const OESystem::OESkewGrid skew(scalar);

    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);

    // A deterministic sweep of the interior, avoiding the faces so both arms
    // sample the same domain.
    std::vector<double> pts;
    for (unsigned int iz = 1; iz + 1 < gp.z_dim; ++iz) {
        for (unsigned int iy = 1; iy + 1 < gp.y_dim; ++iy) {
            for (unsigned int ix = 1; ix + 1 < gp.x_dim; ++ix) {
                pts.push_back(gp.x_origin + (ix + 0.37) * gp.x_spacing);
                pts.push_back(gp.y_origin + (iy + 0.61) * gp.y_spacing);
                pts.push_back(gp.z_origin + (iz + 0.19) * gp.z_spacing);
            }
        }
    }
    const size_t n = pts.size() / 3;
    constexpr int REPEATS = 20;

    double sink = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < REPEATS; ++r) {
        for (size_t i = 0; i < n; ++i) {
            sink += OESystem::OEFloatGridLinearInterpolate(
                scalar, static_cast<float>(pts[i * 3]),
                static_cast<float>(pts[i * 3 + 1]),
                static_cast<float>(pts[i * 3 + 2]), 0.0f);
        }
    }
    auto t1 = std::chrono::steady_clock::now();
    for (int r = 0; r < REPEATS; ++r) {
        for (size_t i = 0; i < n; ++i) {
            sink += interpolate_density_at(gp, values, pts[i * 3], pts[i * 3 + 1],
                                           pts[i * 3 + 2], 0.0);
        }
    }
    auto t2 = std::chrono::steady_clock::now();

    const double oe_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    const double mt_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
    std::cout << "points=" << n << " repeats=" << REPEATS
              << " OEFloatGridLinearInterpolate=" << oe_ms << " ms"
              << " interpolate_density_at=" << mt_ms << " ms"
              << " ratio=" << (oe_ms / mt_ms) << "\n";
    EXPECT_GT(sink, 0.0) << "sink keeps both loops from being optimized away";
}
```

Add `#include <chrono>`, `#include <iostream>`, `#include <string>` and `#include <vector>` to `tests/cpp/test_grid_ops.cpp` if they are not already there. Run it and record both numbers in the task report:

```bash
cmake --build build-debug -j
./build-debug/tests/cpp/maptitude_tests --gtest_also_run_disabled_tests \
  --gtest_filter='InterpolationTiming.*'
```

Report the measured milliseconds. Do not editorialize; Task 7 turns the numbers into the CHANGELOG line.

- [ ] **Step 8: Capture `GUARD_SAMPLES` from OpenEye**

The equivalence guard compares maptitude's interpolation against OpenEye's on the interior, where both agree. Once Task 3 removes the `OEFloatGridLinearInterpolate` call, the guard has no OpenEye arm left to call, so its reference values must be captured here as literals.

Append to `tests/cpp/test_grid_ops.cpp`:

```cpp
// ---- Interpolation equivalence guard (spec §3.4) ----
//
// Fixture: a 4x4x4 isotropic grid with unit spacing whose node origin is the
// Cartesian origin, so a coordinate is its own fractional index.
//
// The value field is deliberately NOT multilinear. A trilinear blend
// reproduces a multilinear field exactly, so a guard built on one would agree
// with any index or weight error that happens to be self-consistent.
namespace {

float GuardFieldValue(const double x, const double y, const double z) {
    return static_cast<float>(x * x + 2.0 * y * y * y - 0.5 * z * z +
                              3.0 * x * y - y * z);
}

// The guard's whole purpose is to compare against OpenEye's scalar-grid
// interpolation, so this arm cannot move to the skew carrier.
OESystem::OEScalarGrid MakeGuardScalarGrid() {  // OE-SCALARGRID-OK: the guard's OpenEye arm
    double minmax[6] = {0.0, 0.0, 0.0, 3.0, 3.0, 3.0};
    OESystem::OEScalarGrid grid(minmax, 1.0);  // OE-SCALARGRID-OK: the guard's OpenEye arm
    for (unsigned int iz = 0; iz < 4u; ++iz) {
        for (unsigned int iy = 0; iy < 4u; ++iy) {
            for (unsigned int ix = 0; ix < 4u; ++ix) {
                grid[iz * 16u + iy * 4u + ix] = GuardFieldValue(ix, iy, iz);
            }
        }
    }
    return grid;
}

// Fractional index, then OEFloatGridLinearInterpolate's return at it.
// Captured in Task 2; the guard's reference after Task 3 removes the call.
struct GuardSample { double f[3]; double expected; };
static constexpr GuardSample GUARD_SAMPLES[] = {
    // Filled in by Step 9 below. Every entry is strictly interior:
    // 0 < f_i < 3 on all three axes, so the domain split does not apply.
};

}  // namespace

TEST(InterpolationEquivalence, MatchesOpenEyeOnTheSharedInteriorDomain) {
    const OESystem::OEScalarGrid scalar = MakeGuardScalarGrid();  // OE-SCALARGRID-OK: the guard's OpenEye arm
    const OESystem::OESkewGrid skew(scalar);
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);

    for (const GuardSample& s : GUARD_SAMPLES) {
        const float oe = OESystem::OEFloatGridLinearInterpolate(
            scalar, static_cast<float>(s.f[0]), static_cast<float>(s.f[1]),
            static_cast<float>(s.f[2]), 0.0f);
        EXPECT_NEAR(oe, s.expected, 1e-5)
            << "pinned reference drifted at (" << s.f[0] << ", " << s.f[1]
            << ", " << s.f[2] << ")";
        EXPECT_NEAR(interpolate_density_at(gp, values, s.f[0], s.f[1], s.f[2], 0.0),
                    s.expected, 1e-5)
            << "maptitude disagrees at (" << s.f[0] << ", " << s.f[1]
            << ", " << s.f[2] << ")";
    }
}
```

Then append the three far-face divergence tests. The guard above covers the shared interior; these cover the three geometries outside it, and they belong **here**, in Task 2, because this is the last task at which the OpenEye arm can still be called. Each asserts both halves on the same coordinates: OpenEye returns the caller's `default_value`, maptitude returns the clamped blend. Task 3 deletes the OpenEye arm once the call is gone, so writing them in Task 3 would leave the departure permanently unpinned.

```cpp
// ---- Far-face divergence (spec §3.4) ----
//
// OEFloatGridLinearInterpolate treats the far face as outside the grid and
// returns the caller's default. maptitude closes the interval and blends from
// the nodes that are there. Each test pins both halves; Task 3 keeps only the
// maptitude half, because by then there is no OpenEye call left to make.
//
// -99.0f is the sentinel default: no value in this field is near it, so a
// "returned the default" result cannot be confused with a blend.

TEST(InterpolationFarFace, DivergesFromOpenEyeAtTheFarCorner) {
    const OESystem::OEScalarGrid scalar = MakeGuardScalarGrid();  // OE-SCALARGRID-OK: the divergence test's OpenEye arm
    const OESystem::OESkewGrid skew(scalar);
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);

    EXPECT_FLOAT_EQ(
        OESystem::OEFloatGridLinearInterpolate(scalar, 3.0f, 3.0f, 3.0f, -99.0f),
        -99.0f);
    // All three fractional indices at n - 1: no blend, the corner node itself.
    EXPECT_NEAR(interpolate_density_at(gp, values, 3.0, 3.0, 3.0, -99.0),
                GuardFieldValue(3.0, 3.0, 3.0), 1e-4);
}

TEST(InterpolationFarFace, DivergesFromOpenEyeOnAFarFace) {
    const OESystem::OEScalarGrid scalar = MakeGuardScalarGrid();  // OE-SCALARGRID-OK: the divergence test's OpenEye arm
    const OESystem::OESkewGrid skew(scalar);
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);

    EXPECT_FLOAT_EQ(
        OESystem::OEFloatGridLinearInterpolate(scalar, 3.0f, 1.5f, 1.5f, -99.0f),
        -99.0f);
    // One index pinned at n - 1, two interior: a bilinear blend of four nodes.
    const double expected =
        0.25 * (GuardFieldValue(3.0, 1.0, 1.0) + GuardFieldValue(3.0, 2.0, 1.0) +
                GuardFieldValue(3.0, 1.0, 2.0) + GuardFieldValue(3.0, 2.0, 2.0));
    EXPECT_NEAR(interpolate_density_at(gp, values, 3.0, 1.5, 1.5, -99.0),
                expected, 1e-4);
}

TEST(InterpolationFarFace, DivergesFromOpenEyeOnAFarEdge) {
    const OESystem::OEScalarGrid scalar = MakeGuardScalarGrid();  // OE-SCALARGRID-OK: the divergence test's OpenEye arm
    const OESystem::OESkewGrid skew(scalar);
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);

    EXPECT_FLOAT_EQ(
        OESystem::OEFloatGridLinearInterpolate(scalar, 3.0f, 3.0f, 1.5f, -99.0f),
        -99.0f);
    // Two indices pinned at n - 1, one interior: a linear blend of two nodes.
    const double expected =
        0.5 * (GuardFieldValue(3.0, 3.0, 1.0) + GuardFieldValue(3.0, 3.0, 2.0));
    EXPECT_NEAR(interpolate_density_at(gp, values, 3.0, 3.0, 1.5, -99.0),
                expected, 1e-4);
}
```

All six expectations are measured against OpenEye 2026.1.0 on this exact fixture, not assumed. The probe output:

```
dims=(4,4,4) xmin=(-0.5,-0.5,-0.5) spacing=1
node (2,1,2) -> 8   GuardFieldValue(2,1,2)=8
interior (1.5,1.5,1.5)       -> 14.75                 hit_default=no
far corner (3,3,3)           -> -99                   hit_default=YES   blend=76.5
far face (3,1.5,1.5)         -> -99                   hit_default=YES   blend=28
far edge (3,3,1.5)           -> -99                   hit_default=YES   blend=84.25
just inside (2.999,1.5,1.5)  -> 27.990501403808594    hit_default=no
```

Three things that reading confirms and the tests depend on. The node origin is the Cartesian origin — `GetXMin()` reports the box corner at `-0.5`, and a coordinate is therefore its own fractional index — so interpolating at `(2, 1, 2)` returns `GuardFieldValue(2, 1, 2)` exactly, which is also what pins the `el = iz * 16 + iy * 4 + ix` linearization `MakeGuardScalarGrid` writes with. OpenEye returns the sentinel on all three far-face geometries, so the departure is real on each, not only at the corner. And the last row is why closing the interval is the correction rather than a second discontinuity: OpenEye's own return approaches `28` continuously as the point approaches the face it then refuses to evaluate on.

- [ ] **Step 9: Fill `GUARD_SAMPLES` with measured values**

Add this temporary `DISABLED_` test to `tests/cpp/test_grid_ops.cpp`, run it, paste its stdout into the `GUARD_SAMPLES` initializer, then delete the temporary test:

```cpp
TEST(InterpolationEquivalence, DISABLED_PrintGuardSamples) {
    const OESystem::OEScalarGrid scalar = MakeGuardScalarGrid();  // OE-SCALARGRID-OK: the guard's OpenEye arm
    const double coords[] = {0.13, 0.5, 1.0, 1.47, 2.0, 2.86};
    std::cout << std::setprecision(17);
    for (double fx : coords) {
        for (double fy : coords) {
            for (double fz : coords) {
                const float v = OESystem::OEFloatGridLinearInterpolate(
                    scalar, static_cast<float>(fx), static_cast<float>(fy),
                    static_cast<float>(fz), 0.0f);
                std::cout << "    {{" << fx << ", " << fy << ", " << fz
                          << "}, " << v << "},\n";
            }
        }
    }
}
```

```bash
cmake --build build-debug -j
./build-debug/tests/cpp/maptitude_tests --gtest_also_run_disabled_tests \
  --gtest_filter='*PrintGuardSamples*'
```

That emits 216 samples. Before pasting, confirm every one is strictly interior — the coordinate list above is bounded by 0.13 and 2.86, so it is, but re-check if you change the list. Add `#include <iomanip>` if needed. Delete `DISABLED_PrintGuardSamples` after pasting; the pinned literals are the artifact, not the printer.

- [ ] **Step 10: Run the whole suite**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected: `0 tests failed`. Everything green at the end of Task 1 still passes, plus the eight new `InterpolateDensityAt` cases, `InterpolationEquivalence.MatchesOpenEyeOnTheSharedInteriorDomain`, and the three `InterpolationFarFace.DivergesFromOpenEye*` cases. Record the new `ctest -N` total and the delta in the task report.

- [ ] **Step 11: Commit**

```bash
git add include/maptitude/Grid.h src/Grid.cpp tests/cpp/CMakeLists.txt \
        tests/cpp/test_interpolation.cpp tests/cpp/test_grid_ops.cpp
git commit -m "feat: add the per-axis trilinear interpolation core"
```

---

## Task 3: Move Grid and GridOps onto the carrier

**Risk tier:** standard — the largest single migration, but every step is covered by the suite Tasks 1 and 2 just built.

**Files:**
- Modify: `include/maptitude/Grid.h:15-17, 42-143`
- Modify: `include/maptitude/GridOps.h:9-11, 37-103`
- Modify: `src/Grid.cpp:23-158`
- Modify: `src/GridOps.cpp` (whole file)
- Modify: `swig/maptitude.i:148, 877` (HEAD numbering; two forced lines only — see Step 12)
- Modify: `python/maptitude/maptitude.py` (regenerated by the build; committed, not hand-edited)
- Test: `tests/cpp/fixtures.h` (12 lines, **first**), `test_fixtures.cpp` (5), `grid_summary.h` (1), `test_grid_ops.cpp` (23), `test_grid_ops_characterization.cpp` (16), `test_grid_io.cpp` (2), `test_input_validation.cpp:850,867,870` (3) — 62 lines total

**Interfaces:**
- Consumes: everything Tasks 1 and 2 produced.
- Produces:
  ```cpp
  // include/maptitude/Grid.h
  std::vector<double> grid_to_vector(const OESystem::OESkewGrid& grid);
  void vector_to_grid(const std::vector<double>& values, OESystem::OESkewGrid& grid);
  double interpolate_density(const OESystem::OESkewGrid& grid,
                             double x, double y, double z, double default_value = 0.0);
  std::vector<double> interpolate_density_batch(const OESystem::OESkewGrid& grid,
                             const std::vector<double>& points, size_t num_points,
                             double default_value = 0.0);
  double interpolate_density_periodic(const OESystem::OESkewGrid& grid,
                             double x, double y, double z,
                             double cell_a, double cell_b, double cell_c,
                             double default_value = 0.0);
  std::vector<double> interpolate_density_periodic_batch(const OESystem::OESkewGrid& grid,
                             const std::vector<double>& points, size_t num_points,
                             double cell_a, double cell_b, double cell_c,
                             double default_value = 0.0);
  std::vector<unsigned int> get_atom_grid_points(const OESystem::OESkewGrid& grid,
                             double x, double y, double z, double radius);

  // include/maptitude/GridOps.h
  void scale_map(OESystem::OESkewGrid& grid, double factor);
  OESystem::OESkewGrid* combine_maps(const OESystem::OESkewGrid& lhs,
                                     const OESystem::OESkewGrid& rhs, MapOp op);
  OESystem::OESkewGrid* diff_to_calc(const OESystem::OESkewGrid& obs_grid,
                                     const OESystem::OESkewGrid& diff_grid);
  OESystem::OESkewGrid* wrap_and_pad_grid(const OESystem::OESkewGrid& grid,
                                     OEChem::OEMolBase& mol,
                                     double cell_a, double cell_b, double cell_c,
                                     double padding = 3.0);
  ```
  Parameter names and defaults are unchanged; only the carrier type moves.

**Expected transient: this task leaves the build slower.** Five sites still hold `OEScalarGrid` and call `interpolate_density` — `src/Metric.cpp:781,861,879,955` and `src/DensityCalculator.cpp:683`. Because the converting constructor is non-explicit, each of those calls now silently deep-copies the whole grid into an `OESkewGrid` temporary, per point. All five are C++, so the C++ suite is what measures them: expect `ctest` to run noticeably longer than at HEAD. **Record the wall time in the task report and move on.** Task 4 converts those five sites and the transient disappears.

**This task also freezes the Python surface.** Steps 7-9 move the returned grid pointer types — `combine_maps`, `diff_to_calc` and `wrap_and_pad_grid` all go from `OEScalarGrid*` to `OESkewGrid*` — while `swig/maptitude.i` still declares the old ones, which makes a rebuilt extension undefined behavior rather than a slow one. Tasks 3 and 4 therefore run no `rebuild()` and no pytest; Task 5 is the first task that may. Step 13 has the generated line and the full argument. Do NOT add an overload, a cache, or any other scaffolding to hide it — that is exactly the dual code path the compatibility budget forbids.

- [ ] **Step 1: Move `tests/cpp/fixtures.h` first**

Every other C++ test file builds on these helpers, so moving them first turns the rest of the migration into follow-the-compiler.

Replace `MakeEmptyGrid`'s body and every `OEScalarGrid` in the file's 12 matching lines. The construction recipe, measured working against 2026.1.0:

```cpp
static inline OESystem::OESkewGrid MakeEmptyGrid(const double half_width,
                                                 const double spacing) {
    const unsigned int n = static_cast<unsigned int>(2.0 * half_width / spacing) + 1u;
    OESystem::OESkewGrid grid;
    if (!grid.SetDim(n, n, n)) {
        throw std::invalid_argument("MakeEmptyGrid: SetDim failed");
    }
    if (!grid.SetUnitCell(static_cast<float>(n * spacing),
                          static_cast<float>(n * spacing),
                          static_cast<float>(n * spacing),
                          90.0f, 90.0f, 90.0f, n, n, n)) {
        throw std::invalid_argument("MakeEmptyGrid: SetUnitCell failed");
    }
    if (!grid.SetMid(0.0f, 0.0f, 0.0f)) {
        throw std::invalid_argument("MakeEmptyGrid: SetMid failed");
    }
    return grid;
}
```

`SetDim` must come before any `GetValues()` call — the value array does not exist until the dimensions are set. Note that `MakeEmptyGrid(hw, sp)` produces `2*hw/sp + 1` nodes per axis, which for `hw = 0.5, sp = 1.0` is 2, not 3.

The other fixture helpers fill values. `OESkewGrid` has no `operator[]`; write through the non-const `GetValues()` on a grid whose dims are already set, hoisted out of the loop:

```cpp
static inline OESystem::OESkewGrid MakeUniformGrid(float value, double half_width, double spacing) {
    OESystem::OESkewGrid grid = MakeEmptyGrid(half_width, spacing);
    float* values = grid.GetValues();
    const unsigned int size = grid.GetSize();
    for (unsigned int i = 0; i < size; ++i) {
        values[i] = value;
    }
    return grid;
}
```

**Change the return type and the body. Do not touch any parameter list in this file.** Every fixture helper keeps the exact parameter order it has at HEAD — `MakeUniformGrid(float value, double half_width, double spacing)`, `MakeEmptyGrid(double half_width, double spacing)`, `MakeGaussianGrid(double cx, double cy, double cz, double sigma, double half_width, double spacing)`, `MakeRampGrid(double half_width, double spacing)`. This matters more here than it looks: every argument these helpers take is an arithmetic literal, so a reorder converts implicitly and **compiles at every call site while building a different grid**. `MakeUniformGrid(10.0f, 2.0, 0.5)` — a 9-node cube of 10.0 — silently becomes a 21-node cube of 0.5 under a `(half_width, spacing, value)` signature, with no diagnostic anywhere. There are thirteen call sites and the failure is invisible:

```bash
git grep -n "MakeUniformGrid" -- 'tests/cpp/*'   # 14 lines: 1 definition + 13 calls
```

They span `generate_pins.cpp:248,256,264,272,280`, `test_grid_ops_characterization.cpp:33,48,63,78,93`, `test_fixtures.cpp:51`, and `test_metric_analytic.cpp:87,132`. The last two are Tier 1 analytic tests, which this plan says must not move — a silent geometry change there would send the implementer chasing a phantom correctness regression through Task 4's attribution step.

Apply the same shape to `MakeGaussianGrid` and `MakeRampGrid`, preserving both their parameter order and their existing value formulas exactly (`MakeRampGrid` is `gx + 10.0f*gy + 100.0f*gz` and throws `std::invalid_argument` when `max_dim > 10`). `MakeNegatedPair`'s return type at `:92-93` spans two lines; move both.

- [ ] **Step 2: Build and let the compiler drive the rest of the test migration**

```bash
cmake --build build-debug -j 2>&1 | /usr/bin/tail -40
```

The non-explicit converting constructor means the compiler will NOT flag every stale use. Work the file list explicitly rather than only chasing errors: `test_fixtures.cpp` (5 lines), `grid_summary.h` (1), `test_grid_ops.cpp` (23), `test_grid_ops_characterization.cpp` (16), `test_grid_io.cpp` (2), `test_input_validation.cpp:850,867,870` (3).

`tests/cpp/test_grid_io.cpp:28` and `:78` read from disk — `OEReadGrid` has an `OESkewGrid` overload (`oegrid/grid_functions.h:58`), so change the declared type and nothing else. `grid[4630]`, `grid[0]` and the `grid[i]` loop become reads through a hoisted `const float* values = grid.GetValues();`. `grid.GetSpacing()` at `:37` becomes `EXPECT_DOUBLE_EQ(get_grid_params(grid).x_spacing, 0.5)` and two siblings for y and z — the fixture is isotropic, so all three hold.

**Seven lines in `test_grid_ops.cpp` do not move, and none of them is in the 62.** The 62 are HEAD lines; Task 2 appended these seven on top, all of them already carrying `// OE-SCALARGRID-OK:`. Grepping the file now returns 30 lines, not 23. Leave the marked ones alone:

```bash
git grep -c OEScalarGrid -- tests/cpp/test_grid_ops.cpp                       # 30
git grep -n OEScalarGrid -- tests/cpp/test_grid_ops.cpp | /usr/bin/grep -c OE-SCALARGRID-OK   # 7
```

The seven are `MakeGuardScalarGrid`'s signature and the grid it builds, the `scalar` local in `InterpolationEquivalence.MatchesOpenEyeOnTheSharedInteriorDomain`, the same local in each of the three `InterpolationFarFace.DivergesFromOpenEye*` tests, and the timing harness's `OESystem::OEScalarGrid scalar;`. Step 11 of this task removes three of them; the other four survive to the end of the plan. If the grep returns anything other than 30 and 7, Task 2 did not finish — stop and reconcile before migrating anything, because an unmarked survivor here is indistinguishable from a line you were supposed to move.

- [ ] **Step 3: Run the C++ suite with `src/` still unmigrated**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: green. The implicit conversion at the library boundary makes this work; it is slow, not wrong. If anything fails here, it is a fixture-migration defect, not a carrier defect — fix it before touching `src/`.

- [ ] **Step 4: Commit the test migration**

```bash
git add tests/cpp/fixtures.h tests/cpp/test_fixtures.cpp tests/cpp/grid_summary.h \
        tests/cpp/test_grid_ops.cpp tests/cpp/test_grid_ops_characterization.cpp \
        tests/cpp/test_grid_io.cpp tests/cpp/test_input_validation.cpp
git commit -m "test: move the Grid and GridOps fixtures onto the skew carrier"
```

- [ ] **Step 5: Move the seven `Grid.h` declarations and fix the docstring**

In `include/maptitude/Grid.h`, delete `class OEScalarGrid;` from the forward-declaration block — nothing in this header names it after this step. Change `const OESystem::OEScalarGrid&` to `const OESystem::OESkewGrid&` (and `OESystem::OEScalarGrid&` to `OESystem::OESkewGrid&` for `vector_to_grid`) in all seven remaining declarations.

Fix the file-level brief at `:3`:

```cpp
 * @brief Utilities for working with OESkewGrid objects.
```

Fix the wrong axis order at `:43`:

```cpp
/**
 * @brief Copy grid values to a flat vector (x-fastest order).
 *
 * Element index is iz * x_dim * y_dim + iy * x_dim + ix.
 *
 * @param grid Input grid.
 * @return Vector of grid values.
 */
```

Document `vector_to_grid`'s new contract:

```cpp
/**
 * @brief Copy values from a flat vector back into a grid.
 *
 * @param values Input values; the size must equal the grid's element count.
 * @param grid Output grid (modified in place).
 * @throws GridError If values.size() does not equal grid.GetSize(). The
 *         previous behavior silently copied the shorter of the two and left
 *         the rest of the grid holding whatever it held before.
 */
```

- [ ] **Step 6: Move `src/Grid.cpp`'s seven functions**

`grid_to_vector` — hoist the value pointer:

```cpp
std::vector<double> grid_to_vector(const OESystem::OESkewGrid& grid) {
    const unsigned int size = grid.GetSize();
    const float* values = grid.GetValues();
    std::vector<double> result(size);
    for (unsigned int i = 0; i < size; ++i) {
        result[i] = values[i];
    }
    return result;
}
```

`vector_to_grid` — raise instead of truncating:

```cpp
void vector_to_grid(const std::vector<double>& values, OESystem::OESkewGrid& grid) {
    const unsigned int size = grid.GetSize();
    if (values.size() != size) {
        std::ostringstream message;
        message << "vector_to_grid needs exactly " << size << " values for this grid, got "
                << values.size() << "; a short vector previously left the tail of the grid "
                   "holding stale density";
        throw GridError(message.str());
    }
    float* out = grid.GetValues();
    for (unsigned int i = 0; i < size; ++i) {
        out[i] = static_cast<float>(values[i]);
    }
}
```

`interpolate_density` — derive once, delegate:

```cpp
double interpolate_density(const OESystem::OESkewGrid& grid,
                           const double x, const double y, const double z,
                           const double default_value) {
    const GridParams gp = get_grid_params(grid);
    return interpolate_density_at(gp, grid.GetValues(), x, y, z, default_value);
}
```

`interpolate_density_batch` — derive once per batch, not per point:

```cpp
std::vector<double> interpolate_density_batch(
    const OESystem::OESkewGrid& grid,
    const std::vector<double>& points,
    const size_t num_points,
    const double default_value) {
    const GridParams gp = get_grid_params(grid);
    const float* values = grid.GetValues();
    std::vector<double> result(num_points);
    for (size_t i = 0; i < num_points; ++i) {
        result[i] = interpolate_density_at(
            gp, values, points[i * 3], points[i * 3 + 1], points[i * 3 + 2],
            default_value);
    }
    return result;
}
```

`interpolate_density_periodic` — the wrap origin moves from the box edge to the node origin:

```cpp
double interpolate_density_periodic(
    const OESystem::OESkewGrid& grid,
    const double x, const double y, const double z,
    const double cell_a, const double cell_b, const double cell_c,
    const double default_value) {
    const GridParams gp = get_grid_params(grid);
    return InterpolateDensityPeriodicAt(gp, grid.GetValues(), x, y, z,
                                           cell_a, cell_b, cell_c, default_value);
}
```

with this anonymous-namespace helper above it, so the batch form can share it. `src/Grid.cpp` already has such a block — Task 1 opened one for `ReadNodeCoord` and `ContainsFractionalIndex`, up beside `get_grid_params` — and reopening it here, next to the two functions that call it, is deliberate: anonymous namespaces merge, and the alternative puts the helper several hundred lines from its only callers. Do not move it up there, and **do not rename it to match its neighbours.** It is internal-linkage, so it is `PascalCase`, while the `interpolate_density_at` it calls one line down is header-declared and therefore `lower_snake_case`. Global Constraints has the rule and why the two spellings sit side by side.

```cpp
namespace {

/// Wrap into the cell relative to the node origin, then interpolate.
/// The wrap origin was GetXMin(), half a spacing below the first node; it is
/// the node origin now, so wrapped points land on the sampled lattice.
double InterpolateDensityPeriodicAt(
    const GridParams& gp, const float* values,
    const double x, const double y, const double z,
    const double cell_a, const double cell_b, const double cell_c,
    const double default_value) {
    double wx = gp.x_origin + std::fmod(x - gp.x_origin, cell_a);
    if (wx < gp.x_origin) wx += cell_a;
    double wy = gp.y_origin + std::fmod(y - gp.y_origin, cell_b);
    if (wy < gp.y_origin) wy += cell_b;
    double wz = gp.z_origin + std::fmod(z - gp.z_origin, cell_c);
    if (wz < gp.z_origin) wz += cell_c;
    return interpolate_density_at(gp, values, wx, wy, wz, default_value);
}

}  // namespace
```

`interpolate_density_periodic_batch` — same hoist:

```cpp
std::vector<double> interpolate_density_periodic_batch(
    const OESystem::OESkewGrid& grid,
    const std::vector<double>& points,
    const size_t num_points,
    const double cell_a, const double cell_b, const double cell_c,
    const double default_value) {
    const GridParams gp = get_grid_params(grid);
    const float* values = grid.GetValues();
    std::vector<double> result(num_points);
    for (size_t i = 0; i < num_points; ++i) {
        result[i] = InterpolateDensityPeriodicAt(
            gp, values, points[i * 3], points[i * 3 + 1], points[i * 3 + 2],
            cell_a, cell_b, cell_c, default_value);
    }
    return result;
}
```

`get_atom_grid_points` — per-axis spacing, and the origin now comes from `gp` rather than a hand-rolled `ElementToSpatialCoord(0)`:

```cpp
std::vector<unsigned int> get_atom_grid_points(
    const OESystem::OESkewGrid& grid,
    const double x, const double y, const double z, const double radius) {
    std::vector<unsigned int> result;

    const GridParams gp = get_grid_params(grid);
    const double r2 = radius * radius;
    const double origin[3] = {gp.x_origin, gp.y_origin, gp.z_origin};
    const double spacing[3] = {gp.x_spacing, gp.y_spacing, gp.z_spacing};
    const unsigned int dim[3] = {gp.x_dim, gp.y_dim, gp.z_dim};
    const double centre[3] = {x, y, z};

    int lo[3], hi[3];
    for (int i = 0; i < 3; ++i) {
        lo[i] = std::max(0, static_cast<int>(
            std::floor((centre[i] - radius - origin[i]) / spacing[i])));
        hi[i] = std::min(static_cast<int>(dim[i]) - 1, static_cast<int>(
            std::ceil((centre[i] + radius - origin[i]) / spacing[i])));
    }

    for (int ix = lo[0]; ix <= hi[0]; ++ix) {
        const double dx = origin[0] + ix * spacing[0] - x;
        for (int iy = lo[1]; iy <= hi[1]; ++iy) {
            const double dy = origin[1] + iy * spacing[1] - y;
            for (int iz = lo[2]; iz <= hi[2]; ++iz) {
                const double dz = origin[2] + iz * spacing[2] - z;
                if (dx * dx + dy * dy + dz * dz <= r2) {
                    result.push_back(static_cast<unsigned int>(
                        iz * static_cast<int>(dim[0]) * static_cast<int>(dim[1]) +
                        iy * static_cast<int>(dim[0]) + ix));
                }
            }
        }
    }

    return result;
}
```

The explanatory comment at the old `:116-118` — about `GetXMin` being offset half a spacing from the first node — no longer applies and should be deleted; `gp.x_origin` *is* the node origin by construction.

- [ ] **Step 7: Move `include/maptitude/GridOps.h`**

Change the forward declaration at `:9-11` to `class OESkewGrid;` and all four signatures. In the two docstrings that say "as determined by OEGridSameGeometry" (`:43`, `:63`), replace with:

```
 * origin, and per-axis spacing) as determined by same_grid_geometry. The
 * returned grid has the same geometry as the input grids.
```

and add to both `@throws` blocks:

```
 * @throws GridError, CellError If either grid's geometry cannot be derived.
 *         same_grid_geometry raises here where OEGridSameGeometry returned
 *         false for a grid it could not compare.
```

- [ ] **Step 8: Move `src/GridOps.cpp` — the four straightforward functions**

Add `#include "maptitude/Grid.h"` to the include block.

`DescribeGeometry` — per-axis, through `gp`:

```cpp
/// Render a grid's geometry for an error message: dimensions, centre, spacing.
static std::string DescribeGeometry(const OESystem::OESkewGrid& grid) {
    const GridParams gp = get_grid_params(grid);
    std::ostringstream out;
    out << std::setprecision(std::numeric_limits<float>::max_digits10);
    out << gp.x_dim << "x" << gp.y_dim << "x" << gp.z_dim
        << " centred at (" << grid.GetXMid() << ", " << grid.GetYMid() << ", "
        << grid.GetZMid() << ") spacing (" << gp.x_spacing << ", "
        << gp.y_spacing << ", " << gp.z_spacing << ")";
    return out.str();
}
```

`GetXMid()` survives on `OESkewGrid` and is the grid centre directly; keep using it.

`scale_map` — hoisted pointer:

```cpp
void scale_map(OESystem::OESkewGrid& grid, const double factor) {
    const unsigned int size = grid.GetSize();
    float* values = grid.GetValues();
    for (unsigned int i = 0; i < size; ++i) {
        values[i] = static_cast<float>(values[i] * factor);
    }
}
```

`combine_maps` — `same_grid_geometry` at `:41`, three hoisted pointers:

```cpp
OESystem::OESkewGrid* combine_maps(
    const OESystem::OESkewGrid& lhs,
    const OESystem::OESkewGrid& rhs,
    const MapOp op) {
    // same_grid_geometry compares dimensions, node origin, per-axis spacing and
    // the unit cell. The previous hand-rolled check ignored the origin, so grids
    // of the same shape at different positions were combined element-wise --
    // mixing densities from different points in space.
    if (!same_grid_geometry(lhs, rhs)) {
        throw GridError("Grids must have identical geometry for combination: left is " +
                        DescribeGeometry(lhs) + ", right is " + DescribeGeometry(rhs));
    }

    auto* result = new OESystem::OESkewGrid(lhs);
    const unsigned int size = result->GetSize();
    const float* lv = lhs.GetValues();
    const float* rv = rhs.GetValues();
    float* out = result->GetValues();

    for (unsigned int i = 0; i < size; ++i) {
        const float lval = lv[i];
        const float rval = rv[i];
        float combined = 0.0f;

        switch (op) {
            case MapOp::ADD:      combined = lval + rval;          break;
            case MapOp::SUBTRACT: combined = lval - rval;          break;
            case MapOp::MIN:      combined = std::min(lval, rval); break;
            case MapOp::MAX:      combined = std::max(lval, rval); break;
        }

        out[i] = combined;
    }

    return result;
}
```

`diff_to_calc` — same shape, three hoisted pointers:

```cpp
OESystem::OESkewGrid* diff_to_calc(
    const OESystem::OESkewGrid& obs_grid,
    const OESystem::OESkewGrid& diff_grid) {
    if (!same_grid_geometry(obs_grid, diff_grid)) {
        throw GridError("Observed and difference grids must have identical geometry: observed is " +
                        DescribeGeometry(obs_grid) + ", difference is " + DescribeGeometry(diff_grid));
    }

    auto* result = new OESystem::OESkewGrid(obs_grid);
    const unsigned int size = result->GetSize();
    const float* obs = obs_grid.GetValues();
    const float* diff = diff_grid.GetValues();
    float* out = result->GetValues();

    for (unsigned int i = 0; i < size; ++i) {
        // rho_calc = rho_obs - 2 * rho_diff
        out[i] = obs[i] - 2.0f * diff[i];
    }

    return result;
}
```

- [ ] **Step 9: Rebuild `wrap_and_pad_grid`**

Five separate changes land here. Take them in order. Three of them move recorded values — (b), (c) and (e) — and each has its own number in the attribution set (9, 7 and 8). None of the three can move a **pin**: no pin-producing path reaches `wrap_and_pad_grid` — `tests/cpp/generate_pins.cpp` does not name it and neither does anything it calls — so what they move is `tests/cpp/test_grid_ops.cpp`, and Step 12 names the affected tests.

**(a) Per-axis geometry replaces the scalar spacing at `:115`.** Delete `const double sp = grid.GetSpacing();` and derive once:

```cpp
    const GridParams gp = get_grid_params(grid);
```

**(b) The midpoint arithmetic at `:140-142` was wrong and the fix is not a translation.** `GetXMin() + (n-1)*sp/2` equals `GetXMid() - sp/2`, so the old code aimed the centroid half a spacing off centre on every axis. `GetXMid()` survives on the carrier and is the centre directly:

```cpp
    const double grid_xmid = grid.GetXMid();
    const double grid_ymid = grid.GetYMid();
    const double grid_zmid = grid.GetZMid();
```

**(c) The padding test at `:178-183` moves to node bounds.** Both edges rise by half a spacing. That is **attribution 7**, and what it moves is `tests/cpp/test_grid_ops.cpp` — no pin reaches this function — so update the literals there rather than repinning anything; Step 12's Group A names the three exposed tests.

```cpp
    // The interpolatable domain is the node span, not the bounding box, so the
    // padding test asks whether the atoms fit inside the nodes. Both edges move
    // up half a spacing relative to the old GetXMin/GetXMax box.
    const double grid_xmin = gp.x_origin;
    const double grid_ymin = gp.y_origin;
    const double grid_zmin = gp.z_origin;
    const double grid_xmax = gp.x_origin + (gp.x_dim - 1) * gp.x_spacing;
    const double grid_ymax = gp.y_origin + (gp.y_dim - 1) * gp.y_spacing;
    const double grid_zmax = gp.z_origin + (gp.z_dim - 1) * gp.z_spacing;
```

Leave the `needs_pad` expression at `:185-191` exactly as it is.

**(d) The `OEScalarGrid(minmax, sp)` constructor at `:200` has no skew equivalent, so reproduce it.** Replace `:196-204`:

```cpp
    // The scalar carrier's extents-box constructor built the padded grid;
    // OESkewGrid has no equivalent, so reproduce it explicitly. Probed against
    // 2026.1.0: for minmax {0,0,0, 9.5,9.5,9.5} at spacing 1.0 this gives dims
    // 10^3, mid 4.75 and node 0 at 0.25 -- the node origin is NOT minmax[0].
    const double minmax[6] = {
        min_x - padding, min_y - padding, min_z - padding,
        max_x + padding, max_y + padding, max_z + padding
    };
    const double src_spacing[3] = {gp.x_spacing, gp.y_spacing, gp.z_spacing};
    unsigned int pad_dim[3];
    double pad_mid[3];
    for (int i = 0; i < 3; ++i) {
        const double extent = minmax[i + 3] - minmax[i];
        pad_dim[i] = static_cast<unsigned int>(extent / src_spacing[i]) + 1u;
        pad_mid[i] = (minmax[i] + minmax[i + 3]) / 2.0;
    }

    auto* padded = new OESystem::OESkewGrid();
    RequireSetter(padded, padded->SetDim(pad_dim[0], pad_dim[1], pad_dim[2]),
                  "SetDim", pad_dim[0], pad_dim[1], pad_dim[2]);
    RequireSetter(padded, padded->SetUnitCell(
                      static_cast<float>(pad_dim[0] * src_spacing[0]),
                      static_cast<float>(pad_dim[1] * src_spacing[1]),
                      static_cast<float>(pad_dim[2] * src_spacing[2]),
                      90.0f, 90.0f, 90.0f,
                      pad_dim[0], pad_dim[1], pad_dim[2]),
                  "SetUnitCell", pad_dim[0] * src_spacing[0],
                  pad_dim[1] * src_spacing[1], pad_dim[2] * src_spacing[2]);
    RequireSetter(padded, padded->SetMid(static_cast<float>(pad_mid[0]),
                                         static_cast<float>(pad_mid[1]),
                                         static_cast<float>(pad_mid[2])),
                  "SetMid", pad_mid[0], pad_mid[1], pad_mid[2]);
```

with this file-static helper near the top of the file:

```cpp
namespace {

/// Throw naming the setter and its arguments when an OESkewGrid setter fails,
/// deleting the partially built grid first. A false return leaves the grid
/// holding its previous geometry, which would otherwise be filled with density
/// sampled for a different box.
template <typename... Args>
void RequireSetter(OESystem::OESkewGrid* grid, const bool ok,
                   const char* setter, Args... args) {
    if (ok) return;
    std::ostringstream message;
    message << "OESkewGrid::" << setter << " rejected (";
    const double values[] = {static_cast<double>(args)...};
    for (size_t i = 0; i < sizeof...(args); ++i) {
        if (i) message << ", ";
        message << values[i];
    }
    message << ") while building the padded grid";
    delete grid;
    throw GridError(message.str());
}

}  // namespace
```

**(e) The wrap anchor moves from the bounding-box edge to the node origin, and this is a behaviour change, not a hoist.** HEAD reads `orig_xmin = grid.GetXMin()` at `:202-204` and wraps about it; the loop below wraps about `gp.x_origin`, half a spacing higher. Those three `orig_*` lines are inside (d)'s replaced range and are **not** carried forward — deleting them is the change. The spec mandates it: its §3.3 table (`:408`) lists `src/GridOps.cpp:202-204` as a mover, "same shift" as `interpolate_density_periodic`. It is **attribution 8**, so a `test_grid_ops.cpp` assertion that moves here is accounted for. Do not "restore" the old anchor to keep a test green, and do not write `gp.x_origin - gp.x_spacing / 2.0` to emulate it.

Measured on the three committed structures, the shift is not cosmetic on two of them and is inert on the third. The box-edge anchor pushed part of the padded grid outside the source on `1d26` and `3q9g` and filled it with the `0.0` default; anchoring at the node origin recovers it. Diffing the two padded grids value by value: **1 932 of 32 928** points change on `1d26`, **525 of 18 375** on `3q9g`, and **0 of 66 096** on `340d`. Every one of those changes runs the same way — `0.0` to real density, none the reverse, and none from one real value to another. The count of points OpenEye refuses to interpolate falls from `1 932` to `0` on `1d26` and from `525` to `0` on `3q9g`; on `340d` it stays at `1 224` and, since no value moves, at the same `1 224` points.

Those figures come from reproducing this function's arithmetic in Python over the three validation assets, because the C++ side has nothing that measures it: no pin calls `wrap_and_pad_grid` (attribution 8), so nothing here will turn a pin red, and no `GRIDOPS_*` pin moving is explained by this change. Read them as the scale of the effect, not as a prediction about the C++ suite. What this step *will* move is `test_grid_ops.cpp`'s padded-grid assertions, enumerated in Step 12.

Then the fill loop at `:206-226`, with `gp` and the source values hoisted:

```cpp
    const GridParams pad_gp = get_grid_params(*padded);
    const float* src_values = grid.GetValues();
    float* out = padded->GetValues();
    const unsigned int size = padded->GetSize();

    for (unsigned int i = 0; i < size; ++i) {
        const unsigned int ix = i % pad_gp.x_dim;
        const unsigned int iy = (i / pad_gp.x_dim) % pad_gp.y_dim;
        const unsigned int iz = i / (pad_gp.x_dim * pad_gp.y_dim);
        const double sx = pad_gp.x_origin + ix * pad_gp.x_spacing;
        const double sy = pad_gp.y_origin + iy * pad_gp.y_spacing;
        const double sz = pad_gp.z_origin + iz * pad_gp.z_spacing;

        double wx = gp.x_origin + std::fmod(sx - gp.x_origin, cell_a);
        if (wx < gp.x_origin) wx += cell_a;
        double wy = gp.y_origin + std::fmod(sy - gp.y_origin, cell_b);
        if (wy < gp.y_origin) wy += cell_b;
        double wz = gp.z_origin + std::fmod(sz - gp.z_origin, cell_c);
        if (wz < gp.z_origin) wz += cell_c;

        out[i] = static_cast<float>(
            interpolate_density_at(gp, src_values, wx, wy, wz, 0.0));
    }

    return padded;
```

- [ ] **Step 10: Write the padded-grid reproduction test**

Append to `tests/cpp/test_grid_ops.cpp`. These are the three cases probed against 2026.1.0; they pin that the hand-built padded grid matches what `OEScalarGrid(minmax, sp)` produced.

```cpp
// The extents-box constructor is the one piece of scalar-carrier geometry the
// skew carrier cannot express, so this test pins the reproduction directly
// rather than trusting it.
TEST(WrapAndPadGrid, ReproducesTheExtentsBoxConstructor) {
    struct Case {
        double minmax[6];
        double spacing;
        unsigned int dim[3];
        double mid[3];
        double node0[3];
    };
    const Case CASES[] = {
        {{0.0, 0.0, 0.0, 9.0, 9.0, 9.0}, 1.0,
         {10u, 10u, 10u}, {4.5, 4.5, 4.5}, {0.0, 0.0, 0.0}},
        {{0.0, 0.0, 0.0, 9.5, 9.5, 9.5}, 1.0,
         {10u, 10u, 10u}, {4.75, 4.75, 4.75}, {0.25, 0.25, 0.25}},
        {{-1.3, 2.7, 0.4, 8.2, 11.1, 5.9}, 0.7,
         {14u, 12u, 8u}, {3.45, 6.90, 3.15}, {-1.10, 3.05, 0.70}},
    };

    for (const Case& c : CASES) {
        // The reference this reproduction is measured against is the scalar
        // carrier's extents-box constructor itself.
        double minmax[6];
        for (int i = 0; i < 6; ++i) minmax[i] = c.minmax[i];
        const OESystem::OEScalarGrid reference(minmax, c.spacing);  // OE-SCALARGRID-OK: the reproduction's reference

        EXPECT_EQ(reference.GetXDim(), c.dim[0]);
        EXPECT_EQ(reference.GetYDim(), c.dim[1]);
        EXPECT_EQ(reference.GetZDim(), c.dim[2]);
        EXPECT_NEAR(reference.GetXMid(), c.mid[0], 1e-5);
        EXPECT_NEAR(reference.GetYMid(), c.mid[1], 1e-5);
        EXPECT_NEAR(reference.GetZMid(), c.mid[2], 1e-5);

        const OESystem::OESkewGrid converted(reference);
        const GridParams gp = get_grid_params(converted);
        EXPECT_NEAR(gp.x_origin, c.node0[0], 1e-5);
        EXPECT_NEAR(gp.y_origin, c.node0[1], 1e-5);
        EXPECT_NEAR(gp.z_origin, c.node0[2], 1e-5);
    }
}
```

All three cases are measured, including the third, which is not in the spec's probe record. The full-precision reading from 2026.1.0 is:

```
minmax=[-1.3, 2.7, 0.4, 8.2, 11.1, 5.9] sp=0.7
   dims=(14, 12, 8)
   mid =(3.4500000476837158, 6.9000000953674316, 3.1500000953674316)
   xmin=(-1.4500000476837158, 2.7000002861022949, 0.35000014305114746)
   skew node0=(-1.0999996662139893, 3.0500001907348633, 0.7000000476837158)
```

Every component is inside the `1e-5` tolerance of the literal above; the largest gap is x, at `3.3e-7`. The relationship the three cases share is `node0 = GetXMin() + spacing/2` on each axis — the scalar carrier reports the box corner, the skew carrier reports the first node, and they differ by half a step. Do **not** re-derive the literals by running the test and pasting the failure message: a test whose expectation is copied from its own output asserts nothing.

- [ ] **Step 11: Reduce the §3.4 equivalence guard and the far-face divergence tests**

`interpolate_density` no longer reaches `OEFloatGridLinearInterpolate` — Step 6 removed that call — so the guard's two arms would now be the same code. Reduce it to the retained isotropic form: keep `MakeGuardScalarGrid` (still marked), keep `GUARD_SAMPLES`, delete the live `OEFloatGridLinearInterpolate` call from the loop body, and compare only maptitude against the pinned literals:

```cpp
TEST(InterpolationEquivalence, MatchesTheValuesOpenEyePinnedInTaskTwo) {
    // Task 2 captured GUARD_SAMPLES from OEFloatGridLinearInterpolate while the
    // OpenEye path still existed. It is gone now, so the literals are the
    // reference: they are what OpenEye returned, not what maptitude returns.
    const OESystem::OEScalarGrid scalar = MakeGuardScalarGrid();  // OE-SCALARGRID-OK: the guard's OpenEye arm
    const OESystem::OESkewGrid skew(scalar);
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);

    for (const GuardSample& s : GUARD_SAMPLES) {
        EXPECT_NEAR(interpolate_density_at(gp, values, s.f[0], s.f[1], s.f[2], 0.0),
                    s.expected, 1e-5)
            << "maptitude disagrees with OpenEye's pinned value at ("
            << s.f[0] << ", " << s.f[1] << ", " << s.f[2] << ")";
    }
}
```

Then reduce the three far-face divergence tests the same way. Task 2 wrote them as `InterpolationFarFace.DivergesFromOpenEyeAtTheFarCorner`, `...OnAFarFace` and `...OnAFarEdge`, each with an OpenEye arm asserting `-99.0f` and a maptitude arm asserting the clamped blend. The OpenEye arm is now unreachable, so **delete the `EXPECT_FLOAT_EQ` line, the `scalar` local and its marker from each** — leaving the blend assertions, whose names no longer describe a comparison and so change with them. The blend values are Task 2's measured ones; do not re-derive them.

```cpp
TEST(InterpolationFarFace, ReturnsTheCornerNodeAtTheFarCorner) {
    const OESystem::OESkewGrid skew(MakeGuardScalarGrid());
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);
    // All three fractional indices at n - 1: no blend, the corner node itself.
    EXPECT_NEAR(interpolate_density_at(gp, values, 3.0, 3.0, 3.0, -99.0),
                GuardFieldValue(3.0, 3.0, 3.0), 1e-4);
}

TEST(InterpolationFarFace, BilinearlyBlendsOnAFarFace) {
    const OESystem::OESkewGrid skew(MakeGuardScalarGrid());
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);
    // One index pinned at n - 1, two interior: a bilinear blend of four nodes.
    const double expected =
        0.25 * (GuardFieldValue(3.0, 1.0, 1.0) + GuardFieldValue(3.0, 2.0, 1.0) +
                GuardFieldValue(3.0, 1.0, 2.0) + GuardFieldValue(3.0, 2.0, 2.0));
    EXPECT_NEAR(interpolate_density_at(gp, values, 3.0, 1.5, 1.5, -99.0),
                expected, 1e-4);
}

TEST(InterpolationFarFace, LinearlyBlendsOnAFarEdge) {
    const OESystem::OESkewGrid skew(MakeGuardScalarGrid());
    const GridParams gp = get_grid_params(skew);
    const float* values = skew.GetValues();
    ASSERT_NE(values, nullptr);
    // Two indices pinned at n - 1, one interior: a linear blend of two nodes.
    const double expected =
        0.5 * (GuardFieldValue(3.0, 3.0, 1.0) + GuardFieldValue(3.0, 3.0, 2.0));
    EXPECT_NEAR(interpolate_density_at(gp, values, 3.0, 3.0, 1.5, -99.0),
                expected, 1e-4);
}
```

That removes three `OE-SCALARGRID-OK` lines from `test_grid_ops.cpp`. `MakeGuardScalarGrid` keeps its two, because the fixture itself still has to be a scalar grid for `OESkewGrid`'s converting constructor to take it.

- [ ] **Step 12: Migrate the two forced `swig/maptitude.i` lines, then build and run the full C++ suite**

The wrapper is compiled by every build (`MAPTITUDE_BUILD_PYTHON` defaults `ON`), and this task changes `scale_map` to take a non-const reference to the new carrier. That is one of the two forms the compiler catches, so the build fails until the `.i` matches. Two lines:

At `:147-151`, add the forward declaration beside the existing one:

```cpp
namespace OESystem {
    class OEScalarGrid;
    class OESkewGrid;
    class OERecord;
    class OEMolRecord;
}
```

Then the single line reading `void scale_map(OESystem::OEScalarGrid& grid, double factor);` — `:877` at HEAD, and by now below that, because Task 1's struct block and this step's forward declaration both pushed it down. Do not compute where: it is the only `scale_map` declaration in the file, so find it by text.

```cpp
void scale_map(OESystem::OESkewGrid& grid, double factor);
```

Nothing else in the `.i` — every other declaration this task's C++ changes touch is a `const OEScalarGrid&` parameter or an `OEScalarGrid*` return, and both of those compile silently against the new signatures (Global Constraints has the table). Task 5 owns them. Without the cross-runtime typemap, which Task 5 also owns, `scale_map`'s wrapper falls back to SWIG's default pointer conversion: it compiles, and it would raise a `TypeError` if called. That is acceptable here only because Step 13 forbids running the extension at all.

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

Expected movement, all of it accounted for by the Global Constraints attribution set, and in two groups that are handled differently.

***Group A — assertions written as literals in `tests/cpp/test_grid_ops.cpp`.*** Fix these in this task; the file ends green.

- `wrap_and_pad_grid` padding decisions shift, because Step 9, sub-step (c) raises both edges by half a spacing — **attribution 7**. The exposed tests are `WrapAndPadGridNoShiftNeeded` (asserts `result == nullptr`), `WrapAndPadGridCreatesPaddedGrid` and `WrapAndPadReturnsNullptrOnlyWhenNoPaddingIsNeeded`.
- `wrap_and_pad_grid` centroid placement shifts — **attribution 9**, Step 9, sub-step (b)'s arithmetic fix. `WrapAndPadGridShiftsCoordinates` asserts the shifted coordinate with `EXPECT_NEAR(..., 0.5)`, and the fix moves it by half a spacing, which is exactly that tolerance.
- **The three periodic-wrap tests are not expected to move**, even though Step 6 really does move the wrap origin (**attribution 8**). All three are relational — `val_direct` against `val_wrapped`, `val_neg`, `val_multi` — so a uniform shift of the origin moves both sides together, and none of their sample points lies in the half-spacing shell, which is the only region where the mapping changes. A red one here is a finding to report, not an expectation to update.

For each Group A assertion that fails, record the old and new values in the task report and update the literal. **Do not repin anything else.** A Tier 1 analytic test that moves is a defect, not a repin: analytic properties do not depend on the carrier.

***Group B — values in the generated `tests/cpp/pin_values.h`.*** Leave these red; `pin_values.h` is generated and Task 7 regenerates it in one commit.

Step 6 replaced `OEFloatGridLinearInterpolate` with `interpolate_density_at` inside `interpolate_density`, and that is **not** a value-neutral swap. OpenEye's kernel takes `float` coordinates and returns a `float`; maptitude's blends in `double` throughout. The two agree to roughly 1e-7 relative — which is why Task 2's guard is written at `1e-5` — while `PIN_RELATIVE_TOLERANCE` in `tests/cpp/test_metric_characterization.cpp` is `1e-12`. So every pin whose metric reads through `interpolate_density` moves **here**, in Task 3. Task 4 owns the call sites; Task 3 owns the callee, and a pin moves when the callee's arithmetic changes.

| pin family | reaches `interpolate_density`? | moves in this task |
|---|---|---|
| `QSCORE_*`, `EDIAM_*`, `COVERAGE_*` | yes — `src/Metric.cpp:781`, `:861`, `:879`, `:955` | **yes**, attribution 3 |
| `FC_*` | yes — `src/DensityCalculator.cpp:683` fills the FFT input through it | **yes**, attribution 3 |
| `RSCC_*`, `RSR_*` | no — they read nodes by index through `get_atom_grid_points` | no |
| `GRIDOPS_*` | no — `scale_map`, the four `combine_maps` ops and `diff_to_calc` are element-wise | no |

**An `RSCC_*`, `RSR_*` or `GRIDOPS_*` pin that goes red in this task is a defect, not a repin.** Nothing this task changes can reach them; if one moves, find out why before going further.

**Record every `needs_pad` flip by name, with its before and after.** Step 9, sub-step (c)'s change to node bounds moves both edges: a higher `grid_xmax` can flip a case from `needs_pad` true to false, and a higher `grid_xmin` can flip one from false to true (the two directions correspond to the comparisons at `src/GridOps.cpp:178-191`). Both directions are possible and they are not symmetric, so a bare count is not enough. For each flipped case write down the test name, the direction, and the two boolean values. Exit criterion 10 requires each of them to reach the CHANGELOG, and Task 7 Step 8 can only write what this step recorded.

**Record the tests this task leaves red, under the heading `PIN-RED (Task 3)` in the report.** That is Group B and nothing else: `pin_values.h` is generated, Task 7 regenerates it in a single commit, and every test reading a pin this task moved stays red from here until then. **This task therefore ends with `ctest` reporting failures, by design.** What is not acceptable is arriving at Task 7 unable to tell those from a genuine regression. Capture the exact names:

```bash
ctest --test-dir build-debug 2>&1 | /usr/bin/sed -n '/The following tests FAILED:/,$p'
```

Paste that block verbatim under the heading, and give each name the deliberate correction that moved it. **A red test you cannot attribute is a defect — fix it in this task; do not add it to the list.** Everything in the block should attribute to 3, and Group A should have left nothing behind; a red name attributing to 7, 8 or 9 means a literal in `test_grid_ops.cpp` was left unfixed, which is a Group A miss rather than a pin. Task 7 Step 4 requires the final red set to equal exactly the union of the `PIN-RED` blocks, so an unattributed name added here defeats the check rather than passing it.

- [ ] **Step 13: Do NOT rebuild or run the Python extension**

**Run no `rebuild()` and no pytest in this task.** From this commit until Task 5 lands, a rebuilt Python extension is not merely stale — it is undefined behavior, and it will not announce itself.

Steps 7-9 changed `combine_maps`, `diff_to_calc` and `wrap_and_pad_grid` to return `OESkewGrid*` — Step 7 the declarations in `include/maptitude/GridOps.h`, Step 8 the first two definitions, Step 9 the third. Their `swig/maptitude.i` declarations (`:877-889` at HEAD) still say `OEScalarGrid*`, and SWIG generates the call with a **C-style cast on the return value**. This is the line in the wrapper generated at HEAD (`build-debug/swig/maptitudePYTHON_wrap.cxx:31273`):

```cpp
      result = (OESystem::OEScalarGrid *)Maptitude::combine_maps((OESystem::OEScalarGrid const &)*arg1,(OESystem::OEScalarGrid const &)*arg2,arg3);
```

Between unrelated class pointers a C-style cast resolves to `reinterpret_cast`. It compiles without a diagnostic, and `%typemap(out)` then hands that misinterpreted pointer to `_maptitude_wrap_as_oe_grid`. `tests/python/test_grid_wrapper.py` calls `combine_maps` directly, so a rebuilt extension runs that path. The argument side is fine — it is the documented deep-copy conversion — but the return side is not recoverable by being careful.

What is and is not safe in this window:

- `cmake --build build-debug -j` is **required, and it will not produce a runnable extension**. It compiles the wrapper into `build-debug` only and installs nothing into `.venv`, which is the property that matters here — not that the object it produces is sound. It is not: it contains the reinterpreted return above. Build it, do not load it.
- `maptitude.__loader__.rebuild()` is **not safe**. It is what installs that object into `.venv`.
- Leaving `.venv` alone keeps it on the last coherent extension. Step 12 does edit `swig/maptitude.i`, so the build regenerates the tracked `python/maptitude/maptitude.py` — but it regenerates it from the two-line change Step 12 made, with `/opt/homebrew/bin/swig` (4.5.0), which is exactly the file that belongs in this commit. `rebuild()` is the operation that would corrupt it, by rewriting the whole file with 4.4.1.

**Measure the transient with `ctest` instead.** The five unconverted `interpolate_density` callers are all C++ (`src/Metric.cpp:781,861,879,955`, `src/DensityCalculator.cpp:683`), and Step 12's C++ suite exercises every one of them. Record the wall time from:

```bash
time ctest --test-dir build-debug --output-on-failure
```

Compare it against the same command at HEAD and put both numbers in the task report. That is a cleaner measurement of the same deep copy than the Python run was, and it does not require standing up a broken extension to get it.

- [ ] **Step 14: Commit**

```bash
/usr/bin/sed -n '2p' python/maptitude/maptitude.py    # must read: # Version 4.5.0
git add include/maptitude/Grid.h include/maptitude/GridOps.h src/Grid.cpp src/GridOps.cpp \
        tests/cpp/test_grid_ops.cpp swig/maptitude.i python/maptitude/maptitude.py
git commit -m "feat: move Grid and GridOps onto the skew carrier"
git status --short
```

`git status` must be clean afterwards.

---

## Task 4: Move DensityCalculator and Metric onto the carrier

**Risk tier:** standard — the metric-moving half of the phase, gated by the characterization pins.

**Files:**
- Modify: `src/DensityCalculator.cpp:220-221, 352-355, 496-498, 674-684, 821-836`
- Modify: `src/Metric.cpp:152-172, 328, 350-351, 414, 436-437, 520, 576, 588, 635, 657-658, 851, 947`
- Modify: `swig/maptitude.i:844, 852` (HEAD numbering; two forced lines only — see Step 11)
- Modify: `python/maptitude/maptitude.py` (regenerated by the build; committed, not hand-edited)
- Test: `tests/cpp/generate_pins.cpp` (26 lines), `test_metric_characterization.cpp` (22), `test_metric_analytic.cpp` (21), `test_density_calculator_characterization.cpp` (10), `test_input_validation.cpp:536-777` (13) — 92 lines total
- Touch and revert within Step 1, never committed: `src/Grid.cpp` (the probe's counters and classifier) — plus probe edits to `src/Metric.cpp` and `tests/cpp/test_metric_characterization.cpp`, both of which this task also modifies for real afterwards

**Interfaces:**
- Consumes: everything Tasks 1-3 produced. In particular `interpolate_density(const OESkewGrid&, …)`, `interpolate_density_at(const GridParams&, const float*, …)`, `grid_contains(const GridParams&, …)`, `get_atom_grid_points(const OESkewGrid&, …)`, `get_unit_cell(const OESkewGrid&)`.
- Produces: no new signatures. Every public entry point in `Metric.h` and `DensityCalculator.h` that names a grid moves from `OEScalarGrid` to `OESkewGrid`; parameter names, order and defaults are unchanged.

**The Python surface is still frozen — read this before you build anything.** Task 3 froze it and this task keeps it frozen. `swig/maptitude.i` still declares `OEScalarGrid*` returns and `const OEScalarGrid&` parameters against C++ that now uses `OESkewGrid`; SWIG converts both with a C-style cast between sibling types, so the wrapper compiles and a rebuilt extension is **undefined behavior**, not a stale one. **Run no `rebuild()` and no pytest in this task** — Step 12 restates the prohibition and Task 3 Step 13 has the generated line and the full argument. `cmake --build build-debug -j` itself is required and is fine: it compiles the wrapper into `build-debug` and installs nothing into `.venv`. Task 5 is the first task that may run `rebuild()`. Do NOT add an overload, a cache, or any other scaffolding to work around the freeze; that is the dual code path the compatibility budget forbids.

- [ ] **Step 1: Run the shell-occupancy probe before changing anything**

**The probe runs on `tests/data/test_map.ccp4`, per metric.** That asset is the isotropic-invariance fixture: the carrier itself is a no-op on it (dims 21³, spacing 0.5, derived spacing bitwise identical to `GetSpacing()` at `0x3f000000` on all three axes), so anything that moves there was moved by one of the deliberate corrections and not by the switch. Running the probe on an anisotropic asset would answer a different question and would not support exit criterion 4.

**Two sites change, and each has exactly one moving bucket.** Classify a sampled point by its fractional index `f_i` against `hi_i = n_i - 1`. Each axis casts a verdict; the point takes the most severe verdict any axis casts, in the order `beyond` > `outer` > `face` > `interior`:

| bucket | axis verdict | old `IsInGrid` | new `grid_contains` | OpenEye interpolate | new `interpolate_density_at` |
|---|---|---|---|---|---|
| `beyond` | `f_i < -0.5` or `f_i > hi_i + 0.5` | no | no | default | default |
| `outer` | `f_i < 0` or `f_i > hi_i` | **yes** | **no** | default | default |
| `face` | `f_i == hi_i` | yes | yes | **default** | **blend** |
| `interior` | `0 < f_i < hi_i` | yes | yes | blend | blend |

The bold cells are the only disagreements, and both were measured against OpenEye 2026.1.0 on Task 2's guard fixture — 4³ nodes at unit spacing with node 0 at the origin, so a coordinate is its own fractional index. Sweeping `f_x` with `f_y = f_z = 1.5` held interior:

```
dims=(4,4,4) box=[-0.5,3.5] node0=0 spacing=1
f_x=-0.600   IsInGrid=no   interp=-99                     hit_default=YES
f_x=-0.500   IsInGrid=yes  interp=-99                     hit_default=YES
f_x=-0.400   IsInGrid=yes  interp=-99                     hit_default=YES
f_x=-0.250   IsInGrid=yes  interp=-99                     hit_default=YES
f_x=-0.001   IsInGrid=yes  interp=-99                     hit_default=YES
f_x=0.000    IsInGrid=yes  interp=5.5                     hit_default=no
f_x=1.500    IsInGrid=yes  interp=14.75                   hit_default=no
f_x=2.999    IsInGrid=yes  interp=27.990501403808594      hit_default=no
f_x=3.000    IsInGrid=yes  interp=-99                     hit_default=YES
f_x=3.250    IsInGrid=yes  interp=-99                     hit_default=YES
f_x=3.500    IsInGrid=no   interp=-99                     hit_default=YES
f_x=3.600    IsInGrid=no   interp=-99                     hit_default=YES
```

Read the two disagreements off it:

- **At a containment precheck, only `outer` moves.** `IsInGrid` admits the half-spacing shell and `grid_contains` does not, so an atom centre there stops being scored. `face` does not move here: `IsInGrid` and `grid_contains` both accept `f == hi`.
- **At an interpolation call, only `face` moves.** Everywhere else the old and new paths agree — *including the whole `outer` shell*, because HEAD's `IsInGrid` gate inside `interpolate_density` was redundant there: `OEFloatGridLinearInterpolate` already returned the caller's default for every `f` outside `[0, hi)`. The `-0.4`, `-0.25` and `3.25` rows are that measurement — `IsInGrid` says yes and the interpolation hands back the sentinel anyway.

**That is why both sites must be instrumented, not just `interpolate_density`.** RSCC and RSR never call it. They read nodes by index through `get_atom_grid_points` (`src/Metric.cpp:338`, `:424`), whose index range is clamped to `[0, n-1]` and does not move; their only exposure to this phase is the precheck at `:328` and `:414`. A probe wired to the interpolation path alone would report both moving buckets as zero for those two metrics *unconditionally*, and the reading rule below would then license keeping bit-invariance assertions that nothing had tested.

Four buckets rather than two so that the four counts sum to the number of points sampled. A classifier that mis-sorts a point shows up as a sum that does not match; two buckets would swallow it.

**Instrument `src/Grid.cpp`.** Add `#include <cstdio>`, then put this above `interpolate_density`:

```cpp
// ---- TEMPORARY shell-occupancy probe: Task 4 Step 1 only. ----
// Reverted at the end of this step; nothing here is committed.
namespace {

struct ProbeBuckets {
    unsigned long beyond = 0, outer = 0, face = 0, interior = 0;
};
ProbeBuckets g_precheck, g_interp;

void ProbeTally(ProbeBuckets& b, const OESystem::OESkewGrid& grid,
                const double x, const double y, const double z) {
    const GridParams gp = get_grid_params(grid);
    double f[3] = {0.0, 0.0, 0.0};
    grid_fractional_index(gp, x, y, z, f[0], f[1], f[2]);
    const double hi[3] = {gp.x_dim - 1.0, gp.y_dim - 1.0, gp.z_dim - 1.0};
    bool beyond = false, outer = false, face = false;
    for (int i = 0; i < 3; ++i) {
        if (!std::isfinite(f[i]) || f[i] < -0.5 || f[i] > hi[i] + 0.5) beyond = true;
        else if (f[i] < 0.0 || f[i] > hi[i]) outer = true;
        else if (f[i] == hi[i]) face = true;
    }
    if (beyond) ++b.beyond;
    else if (outer) ++b.outer;
    else if (face) ++b.face;
    else ++b.interior;
}

}  // namespace

void ProbePrecheck(const OESystem::OESkewGrid& grid,
                   const double x, const double y, const double z) {
    ProbeTally(g_precheck, grid, x, y, z);
}

void ProbeInterp(const OESystem::OESkewGrid& grid,
                 const double x, const double y, const double z) {
    ProbeTally(g_interp, grid, x, y, z);
}

void ProbeReset() { g_precheck = ProbeBuckets(); g_interp = ProbeBuckets(); }

// Bucket order in both output arrays: beyond, outer, face, interior.
void ProbeCounts(unsigned long precheck_out[4], unsigned long interp_out[4]) {
    const ProbeBuckets* src[2] = {&g_precheck, &g_interp};
    unsigned long* dst[2] = {precheck_out, interp_out};
    for (int s = 0; s < 2; ++s) {
        dst[s][0] = src[s]->beyond;
        dst[s][1] = src[s]->outer;
        dst[s][2] = src[s]->face;
        dst[s][3] = src[s]->interior;
    }
}

void ProbeReport(const char* label) {
    std::fprintf(stderr,
                 "probe %-9s precheck beyond=%lu outer=%lu face=%lu interior=%lu"
                 " | interp beyond=%lu outer=%lu face=%lu interior=%lu\n",
                 label, g_precheck.beyond, g_precheck.outer, g_precheck.face,
                 g_precheck.interior, g_interp.beyond, g_interp.outer,
                 g_interp.face, g_interp.interior);
}
```

Then make `ProbeInterp(grid, x, y, z);` the first statement of `interpolate_density`, above the `gp` derivation. `ProbeTally` derives its own `gp`; that is one extra `get_grid_params` per sample and no extra grid copy, because the conversion from the caller's scalar grid has already happened by then.

**Instrument the six prechecks in `src/Metric.cpp`.** Add, inside the existing `namespace Maptitude {` block near the top of the file:

```cpp
// TEMPORARY: Task 4 Step 1 shell-occupancy probe, defined in src/Grid.cpp.
void ProbePrecheck(const OESystem::OESkewGrid& grid, double x, double y, double z);
```

and insert `ProbePrecheck(grid, x, y, z);` immediately above each of the six `if (!grid.IsInGrid(` lines at `:328`, `:414`, `:520`, `:635`, `:851` and `:947`. At all six, `grid` is still an `OEScalarGrid`, so the converting constructor deep-copies the whole 21³ grid once per call — once per atom, at every site the probe reaches. Leave it; this is a throwaway.

`:520` is `RequireSomeAtomCanSweep`, a Q-score validation helper rather than a scorer, so its `outer` count reports a *validation* change and lands in the qscore row. Say so when you record the numbers.

**Add two `DISABLED_` tests to `tests/cpp/test_metric_characterization.cpp`.** In its anonymous namespace:

```cpp
// TEMPORARY: Task 4 Step 1 shell-occupancy probe.
std::string ProbeMapPath() {
    return std::string(MAPTITUDE_TEST_DATA_DIR) + "/test_map.ccp4";
}

/// Three carbons placed by fractional index on test_map.ccp4's lattice, whose
/// node origin is (-5, -5, -5) at 0.5 spacing with 21 nodes per axis:
///   (0, 0, 0)      -> f = (10, 10, 10)     interior
///   (5.0, 0, 0)    -> f = (20, 10, 10)     exactly on the far x face
///   (0, 5.125, 0)  -> f = (10, 20.25, 10)  in the outer half-spacing shell
/// All three are exact in binary, so the far-face atom lands on f == hi rather
/// than near it. The bonds exist so EDIAm's midpoint loop is not empty.
OEChem::OEGraphMol MakeProbeMol() {
    OEChem::OEGraphMol mol;
    const double coords[3][3] = {
        {0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}, {0.0, 5.125, 0.0}};
    OEChem::OEAtomBase* atoms[3];
    for (int i = 0; i < 3; ++i) {
        atoms[i] = mol.NewAtom(6);
        mol.SetCoords(atoms[i], coords[i]);
        OEChem::OEResidue residue;
        residue.SetName("LIG");
        residue.SetResidueNumber(1);
        residue.SetChainID('A');
        residue.SetBFactor(0.0);
        OEChem::OEAtomSetResidue(atoms[i], residue);
    }
    mol.NewBond(atoms[0], atoms[1], 1);
    mol.NewBond(atoms[0], atoms[2], 1);
    return mol;
}
```

and at file scope, beside the other tests:

```cpp
namespace Maptitude {
void ProbePrecheck(const OESystem::OESkewGrid& grid, double x, double y, double z);
void ProbeReset();
void ProbeCounts(unsigned long precheck_out[4], unsigned long interp_out[4]);
void ProbeReport(const char* label);
}  // namespace Maptitude

// A zero row is only evidence if the counters can be made nonzero. This test
// puts one point in each bucket and fails if any lands in the wrong one.
TEST(ShellOccupancy, DISABLED_ProbeWiring) {
    OESystem::OEScalarGrid grid;
    ASSERT_TRUE(OESystem::OEReadGrid(ProbeMapPath(), grid));
    ProbeReset();
    ProbePrecheck(grid, 0.0, 0.0, 0.0);      // f_x = 10     interior
    ProbePrecheck(grid, 5.0, 0.0, 0.0);      // f_x = 20     face
    ProbePrecheck(grid, 5.125, 0.0, 0.0);    // f_x = 20.25  outer
    ProbePrecheck(grid, 5.3, 0.0, 0.0);      // f_x = 20.6   beyond
    ProbeReport("wiring");

    unsigned long pre[4] = {0, 0, 0, 0}, interp[4] = {0, 0, 0, 0};
    ProbeCounts(pre, interp);
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(pre[i], 1u) << "precheck bucket " << i;   // one point each
        EXPECT_EQ(interp[i], 0u) << "interp bucket " << i;  // nothing interpolated
    }
}

TEST(ShellOccupancy, DISABLED_PerMetric) {
    OESystem::OEScalarGrid grid;
    ASSERT_TRUE(OESystem::OEReadGrid(ProbeMapPath(), grid));
    OEChem::OEGraphMol mol = MakeProbeMol();

    ProbeReset(); rscc(mol, grid, RESOLUTION, nullptr, &grid); ProbeReport("rscc");
    ProbeReset(); rsr(mol, grid, RESOLUTION, nullptr, &grid);  ProbeReport("rsr");
    ProbeReset(); qscore(mol, grid, RESOLUTION);               ProbeReport("qscore");
    ProbeReset(); ediam(mol, grid, RESOLUTION);                ProbeReport("ediam");
    ProbeReset(); coverage(mol, grid);                         ProbeReport("coverage");
}
```

`DISABLED_ProbeWiring` both prints and asserts, so a mis-sorted point fails the test rather than waiting to be spotted in the output. Its row must read `precheck beyond=1 outer=1 face=1 interior=1 | interp beyond=0 outer=0 face=0 interior=0`. If it does not, the classifier is wrong and every row below it is worthless — fix it before reading the metric rows.

The map is passed as **both** obs and calc. RSCC and RSR throw `GridError("calc_grid is required (auto-generation not yet supported)")` on a null calc grid (`src/Metric.cpp:314-316`, `:400-402`), so they need one; using the same grid keeps the sampled geometry identical to the other three metrics' and keeps `DensityCalculator::Calculate` out of the probe entirely. The scores are meaningless — RSCC will be 1 and RSR 0 — and that is fine. The counters are the deliverable.

Build and run:

```bash
cmake --build build-debug -j
./build-debug/tests/cpp/maptitude_tests --gtest_also_run_disabled_tests \
  --gtest_filter='*ShellOccupancy*' 2>&1 | /usr/bin/grep probe
```

Record all six rows in the task report. The five metric rows partition the metrics for the rest of the phase:

- **`precheck.outer == 0` and `interp.face == 0` → the metric is proven unchanged on this asset.** Keep its bit-invariance assertion; do not let Task 7 repin it. A pin that moves for such a metric is a defect.
- **Either nonzero → the metric is expected to move.** Record which, and carry that attribution into Task 7 Step 6: `precheck.outer` is attribution 2 (the narrowed domain), `interp.face` is attribution 3 (the closed far face).
- **`beyond`, `interior`, `precheck.face` and `interp.outer` never imply a change.** They are there to make the sum checkable.

The rule is one-sided in the safe direction. The probe observes the pre-Task-4 code, which still scores the shell atom, so a sample it takes from an atom that Task 4 will drop can only inflate `interp.face` — turning an "unchanged" verdict into "moves" for a metric that already moves via `precheck.outer`. It cannot produce a false "unchanged": the sampled geometry is driven by atom coordinates and grid geometry, and this phase changes neither. Step 5's Q-score radial step is the one exception, and it is inert here because the map is isotropic — which is the whole reason the probe runs on this asset.

Then **remove the instrumentation** — invert all three files' edits, and confirm:

```bash
git status --short src/Grid.cpp src/Metric.cpp tests/cpp/test_metric_characterization.cpp
```

prints nothing. The numbers are the deliverable; the instrumentation is not. Note that `DISABLED_PerMetric` deliberately carries no `// OE-SCALARGRID-OK:` marker on its `OESystem::OEScalarGrid grid;` lines, so if the removal is skipped Task 7 Step 1's audit trips on it.

- [ ] **Step 2: Move `src/Metric.cpp`'s two stats loops**

```cpp
static MapStats compute_map_stats(const OESystem::OESkewGrid& grid) {
    const unsigned int size = grid.GetSize();
    if (size == 0) return {};
    const float* raw = grid.GetValues();
    std::vector<double> values(size);
    for (unsigned int i = 0; i < size; ++i) {
        values[i] = raw[i];
    }
    return detail::compute_map_stats(values);
}

static void get_map_normalization(const OESystem::OESkewGrid& grid,
                                  double& A, double& B) {
    const unsigned int size = grid.GetSize();
    if (size == 0) { A = 1.0; B = 0.0; return; }
    const float* raw = grid.GetValues();
    std::vector<double> values(size);
    for (unsigned int i = 0; i < size; ++i) {
        values[i] = raw[i];
    }
    detail::get_map_normalization(values.data(), values.size(), A, B);
}
```

- [ ] **Step 3: Move the six containment prechecks**

At `src/Metric.cpp:328` (RSCC), `:414` (RSR), `:520` (`RequireSomeAtomCanSweep`), `:635` (Q-score), `:851` (EDIAm) and `:947` (coverage), replace

```cpp
            if (!grid.IsInGrid(static_cast<float>(x),
                               static_cast<float>(y),
                               static_cast<float>(z))) {
```

with

```cpp
            if (!grid_contains(gp, x, y, z)) {
```

Each of the six lives inside a function that already has, or now needs, one `const GridParams gp = get_grid_params(grid);` hoisted above its loop. Derive it once per function, immediately after the grid parameter is available — never inside the atom loop.

These six are the only prechecks whose behavior changes numerically: an atom in the outer half-spacing shell now scores NaN (or, at `:520`, is skipped) where it previously scored. Step 1's probe measured how often that happens.

- [ ] **Step 4: Move the two paired-read loops**

At `src/Metric.cpp:350-351` (RSCC) and `:436-437` (RSR):

```cpp
            for (unsigned int idx : pts) {
                obs_vals.push_back(obs_values[idx]);
                calc_vals.push_back(calc_values[idx]);
            }
```

with, hoisted above the residue loop in each function:

```cpp
    const float* obs_values = grid.GetValues();
    const float* calc_values = calc_grid->GetValues();
```

- [ ] **Step 5: Fix the Q-score radial step**

At `src/Metric.cpp:575-576`, replace the scalar spacing:

```cpp
    constexpr int MIN_SHELLS = 7;
    const GridParams gp = get_grid_params(grid);
    // The finest sampled direction sets the shell interval: a step taken from a
    // coarser axis would skip nodes along the fine one.
    const double grid_spacing = std::min({gp.x_spacing, gp.y_spacing, gp.z_spacing});
```

Add `#include <algorithm>` if it is not already included. The two uses at `:588` and `:657-658` then need no further change — but delete the now-redundant `static_cast<double>` at `:657`, since `grid_spacing` is already a `double`.

- [ ] **Step 6: Move the four `interpolate_density` call sites**

`src/Metric.cpp:781` (Q-score shell samples), `:861` (EDIAm centre), `:879` (EDIAm bond midpoints), `:955` (coverage). Each is inside a loop. Replace the grid-taking form with the derived form, using the `gp` its function already hoists plus a hoisted value pointer:

```cpp
    const float* values = grid.GetValues();
```
```cpp
                const double rho = interpolate_density_at(gp, values, px, py, pz, 0.0);
```

Keep the existing coordinate expressions and default values exactly.

- [ ] **Step 7: Move `src/DensityCalculator.cpp`'s six sites**

Six locations in four groups, so the count is checkable: (a) is one, (b) is two, (c) is two, (d) is one.

**(a) `InterpolateUCToGrid`'s signature at `:220-221`:**

```cpp
    const OESystem::OESkewGrid& out_template,
    OESystem::OESkewGrid& out_grid) {
```

and the write at `:268`, through a pointer hoisted above the triple loop:

```cpp
    float* out_values = out_grid.GetValues();
```
```cpp
                out_values[elem] = static_cast<float>(val);
```

**(b) The FFT sampling counts at `:352-355` and `:496-498`.** The scalar spacing is gone. The counts must come from the cell edges the calculator already read at `:352-354`, not from `GetUnitCell` — `pimpl_->cell` is the validated one. Delete `:355` and replace `:496-498`:

```cpp
    // The FFT grid samples the unit cell, so its counts come from the cell
    // edges and the map's per-axis intervals. Deriving them from one scalar
    // spacing resampled two of the three axes: on 1d26 the header says
    // 48x48x24 and a scalar spacing gives 48x48x27.
    const GridParams obs_gp = get_grid_params(obs_grid);
    const double edges[3] = {a, b, c};
    const double intervals[3] = {obs_gp.x_spacing, obs_gp.y_spacing, obs_gp.z_spacing};
    const char* const EDGE_NAMES[3] = {"a", "b", "c"};
    int counts[3];
    for (int i = 0; i < 3; ++i) {
        counts[i] = static_cast<int>(std::round(edges[i] / intervals[i]));
        if (counts[i] < 1) continue;  // reported by the existing check below
        const double implied = edges[i] / counts[i];
        if (std::abs(implied - intervals[i]) / intervals[i] > 1e-3) {
            std::ostringstream message;
            message << "Cell edge " << EDGE_NAMES[i] << " = " << edges[i]
                    << " A does not divide into the map's node interval of "
                    << intervals[i] << " A: " << counts[i] << " samples imply "
                    << implied << " A, a relative disagreement of "
                    << std::abs(implied - intervals[i]) / intervals[i]
                    << " (limit 1e-3). The map and the cell describe different samplings";
            throw GridError(message.str());
        }
    }
    const int nx = counts[0];
    const int ny = counts[1];
    const int nz = counts[2];
```

The `nx < 1 || ny < 1 || nz < 1` rejection at `:503-512` stays where it is — the `continue` above defers to it so the coarse-spacing message still wins for a zero count — but **its body will not compile unchanged**. It prints `sp`, which step (b) just deleted:

```cpp
        message << "Grid spacing " << sp << " A is too coarse for cell edge " << axis << " = "
```

Rewrite the block to name the failing axis's own interval. It already selects `edge`, `axis` and `dim` by the same three-way test, so this collapses into the arrays step (b) introduced:

```cpp
    if (nx < 1 || ny < 1 || nz < 1) {
        const int failing = (nx < 1) ? 0 : (ny < 1) ? 1 : 2;
        std::ostringstream message;
        message << "Node interval " << intervals[failing] << " A is too coarse for cell edge "
                << EDGE_NAMES[failing] << " = " << edges[failing]
                << " A: the FFT grid would be " << counts[failing]
                << " points along that axis. Use a spacing below half the shortest cell edge";
        throw GridError(message.str());
    }
```

**Keep the substring `too coarse`.** `tests/cpp/test_input_validation.cpp:716` asserts on it:

```cpp
        EXPECT_NE(std::string(error.what()).find("too coarse"), std::string::npos)
```

That test keeps passing on the wording above. Nothing else in `tests/` or `python/` matches this message, so the rest of the text is free to change — and it should, because the message is now per-axis: it reports the interval of the axis that actually failed rather than one scalar that no longer exists.

**(c) The FFT sampling loop at `:675-684` — the origin reads *and* the `interpolate_density` call.** `GetXMin()` is gone, so the sampling starts at the first node. The call on `:683-684` is the fifth of the five `interpolate_density` callers, and it is the one that matters most: after Task 3 it takes a `GridParams` derivation on every invocation, and this loop runs `nx*ny*nz` times over the FFT sampling volume — hundreds of thousands of points on the real assets. Leaving it would put a node walk through `ElementToSpatialCoord` inside the hottest loop in the library. Replace both together, hoisting the value pointer above the outer loop:

```cpp
        const float* obs_values = obs_grid.GetValues();
        for (int i = 0; i < nx; ++i) {
            const double x = obs_gp.x_origin + (static_cast<double>(i) / nx) * a;
            for (int j = 0; j < ny; ++j) {
                const double y = obs_gp.y_origin +
                                 (static_cast<double>(j) / ny) * b;
                for (int k = 0; k < nz; ++k) {
                    const double z = obs_gp.z_origin +
                                     (static_cast<double>(k) / nz) * c;
                    const size_t flat = i * ny * nz + j * nz + k;
                    obs_in[flat][0] =
                        interpolate_density_at(obs_gp, obs_values, x, y, z, 0.0);
```

`obs_gp` comes from (b)'s hoist at the top of `Calculate`. This `obs_values` and (d)'s are in disjoint scopes — this one is inside the FFTW block that closes before `:800`, (d)'s is at function scope after it — so both declarations stand and neither shadows the other.

**(d) The global scaling loop at `:821-836`.** Replace the `IsInGrid` gate and both `OEFloatGridLinearInterpolate` calls, hoisting the calc grid's geometry and both value pointers above the atom loop:

```cpp
    const GridParams calc_gp = get_grid_params(*calc_grid);
    const float* obs_values = obs_grid.GetValues();
    const float* calc_values = calc_grid->GetValues();
```
```cpp
        if (grid_contains(obs_gp, fx, fy, fz)) {
            const double obs_val = interpolate_density_at(obs_gp, obs_values, fx, fy, fz, 0.0);
            const double calc_val = interpolate_density_at(calc_gp, calc_values, fx, fy, fz, 0.0);
```

and the rescale at `:833-836`:

```cpp
        float* out = calc_grid->GetValues();
        const unsigned int grid_sz = calc_grid->GetSize();
        for (unsigned int i = 0; i < grid_sz; ++i) {
            out[i] = static_cast<float>(out[i] * k_scale);
        }
```

- [ ] **Step 8: Move the public headers**

Change every `OEScalarGrid` in `include/maptitude/Metric.h` and `include/maptitude/DensityCalculator.h` to `OESkewGrid`, including the forward-declaration blocks. Confirm nothing is left:

```bash
git grep -n OEScalarGrid -- include/ src/
```

Expected: no output. If anything remains, it is a missed site — the compiler will not have flagged it.

- [ ] **Step 9: Move the 92 test lines**

`generate_pins.cpp` (26), `test_metric_characterization.cpp` (22), `test_metric_analytic.cpp` (21), `test_density_calculator_characterization.cpp` (10), and the 13 lines of `test_input_validation.cpp` between `:536` and `:777`. These are mostly type-name changes on locals built from `fixtures.h` helpers, which Task 3 already moved. Value reads become hoisted `GetValues()` pointers; `GetSpacing()` reads become `get_grid_params(...).x_spacing` and siblings.

- [ ] **Step 10: Pin the two sampling-count contracts**

Append to `tests/cpp/test_density_calculator_characterization.cpp`:

**These two tests cannot use the shared fixtures.** `MakeEmptyGrid` calls `SetUnitCell`, and every other helper in `fixtures.h` routes through it, so every fixture grid is cell-bearing — `ASSERT_FALSE(grid.HasUnitCell())` on a `MakeUniformGrid` result would fail. Both tests build their grids directly. The construction below is measured against 2026.1.0: `SetDim` + `SetSpacing` + `SetMid` with no `SetUnitCell` yields `HasUnitCell() == false` and a working `ElementToSpatialCoord`, and node 0 lands at `(0, 0, 0)` with node 9260 at `(10, 10, 10)`.

```cpp
namespace {

/// Build a 21x21x21 grid spanning [0, 10] on each axis, with no unit cell of
/// its own. Deliberately not a `fixtures.h` helper: those all call
/// `SetUnitCell`, which is the property these two tests need absent.
OESystem::OESkewGrid MakeCelllessGrid(float value) {
    OESystem::OESkewGrid grid;
    EXPECT_TRUE(grid.SetDim(21u, 21u, 21u));
    EXPECT_TRUE(grid.SetSpacing(0.5f));
    EXPECT_TRUE(grid.SetMid(5.0f, 5.0f, 5.0f));
    float* values = grid.GetValues();
    EXPECT_NE(values, nullptr);
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        values[i] = value;
    }
    return grid;
}

}  // namespace

TEST(DensityCalculatorSampling, SucceedsOnAGridWithNoUnitCell) {
    // The FFT counts come from the constructor's cell and the map's node
    // intervals, not from the grid's own cell, so a grid carrying no cell is
    // not an error. The 0.5 A interval divides all three edges exactly
    // (20/0.5 = 40, 25/0.5 = 50, 30/0.5 = 60), so the divisibility guard
    // Step 7(b) added passes.
    OESystem::OESkewGrid obs = MakeCelllessGrid(1.0f);
    ASSERT_FALSE(obs.HasUnitCell());

    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);

    DensityCalculator calc(cell, symops);
    std::unique_ptr<OESystem::OESkewGrid> fc(calc.Calculate(mol, obs, 2.0));
    ASSERT_NE(fc, nullptr);
}

TEST(DensityCalculatorSampling, UsesTheConstructorCellNotTheGridCell) {
    // Two grids with identical node geometry, one carrying a unit cell that
    // disagrees with the calculator's (10.5 A cubic against 20x25x30), must
    // produce identical output -- the grid's own cell is never read.
    //
    // Measured: layering SetUnitCell(10.5, 10.5, 10.5, 90, 90, 90, 21, 21, 21)
    // onto this grid leaves every ElementToSpatialCoord result bit-identical,
    // so the only difference between the two inputs is HasUnitCell().
    OESystem::OESkewGrid without_cell = MakeCelllessGrid(1.0f);
    OESystem::OESkewGrid with_wrong_cell = MakeCelllessGrid(1.0f);
    ASSERT_TRUE(with_wrong_cell.SetUnitCell(10.5f, 10.5f, 10.5f,
                                            90.0f, 90.0f, 90.0f,
                                            21u, 21u, 21u));
    ASSERT_FALSE(without_cell.HasUnitCell());
    ASSERT_TRUE(with_wrong_cell.HasUnitCell());

    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);

    DensityCalculator calc(cell, symops);
    std::unique_ptr<OESystem::OESkewGrid> a(calc.Calculate(mol, without_cell, 2.0));
    std::unique_ptr<OESystem::OESkewGrid> b(calc.Calculate(mol, with_wrong_cell, 2.0));
    ASSERT_NE(a, nullptr);
    ASSERT_NE(b, nullptr);

    const GridSummary sa = Summarize(*a);
    const GridSummary sb = Summarize(*b);
    EXPECT_DOUBLE_EQ(sa.sum, sb.sum);
    EXPECT_DOUBLE_EQ(sa.sum_sq, sb.sum_sq);
    EXPECT_DOUBLE_EQ(sa.min, sb.min);
    EXPECT_DOUBLE_EQ(sa.max, sb.max);
    EXPECT_DOUBLE_EQ(sa.index_moment, sb.index_moment);
}
```

Note what the second test does **not** assert. `Calculate` writes its result into a grid built from the *observed* grid's geometry (`src/DensityCalculator.cpp:221-268`); `nx`, `ny`, `nz` size the internal FFT working array only. So the returned grid has the obs grid's 21x21x21 dimensions, not the constructor cell's 40x50x60 — an assertion that the result's dimensions match the FFT counts would fail on correct code. The differential comparison above tests the actual claim without depending on either number.

- [ ] **Step 11: Migrate the two forced `swig/maptitude.i` lines, build, and account for every moved pin**

This task changes `rscc` and `rsr` to take `const OESkewGrid* calc_grid`. A `const`-pointer parameter is the other form the compiler catches, so the build fails until the `.i` matches. Two lines — `:844` and `:852` at HEAD, and below that by now, because Tasks 1 and 3 both grew the file above them. Do not compute how far. **Both read identically**, so find them by their surrounding declarations, `rscc` and `rsr`, and never by number:

```cpp
    const OESystem::OESkewGrid* calc_grid = nullptr,
```

Task 3 already added `class OESkewGrid;` to the forward-declaration block, so nothing else is needed. Change nothing else in the `.i` — the rest compiles silently against the new signatures and belongs to Task 5 (Global Constraints has the table).

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
```

**The suite arrives already red, and that is expected.** Task 3 Step 12 left `PIN-RED (Task 3)` failing on purpose — every pin whose metric reads through `interpolate_density` moved when the kernel became maptitude's own — and `tests/cpp/pin_values.h` is not regenerated until Task 7 Step 5. So the block this command prints is a **superset** of what this task moved:

```bash
ctest --test-dir build-debug 2>&1 | /usr/bin/sed -n '/The following tests FAILED:/,$p'
```

**`PIN-RED (Task 4)` is the difference: the names in that block that are not in Task 3's block.** Read Task 3's report for its list rather than reconstructing it — a name silently carried into the wrong block cannot be caught later, because Task 7 checks the union and the union is the same either way. Put all three sets in the report: the block verbatim, Task 3's block, and the difference.

Every name in the difference needs an attribution, by number, against **the attribution set in Global Constraints**. Do not restate the list; cite it. This task's corrections are 2, 4, 5 and 6, so those are the numbers to expect. A name in the difference that attributes to 3 means Task 3's block was recorded short — reconcile the two reports before continuing, rather than adopting the name here. A name attributing to 7, 8 or 9 means a Group A literal in `test_grid_ops.cpp` was left unfixed in Task 3; that is a missed edit, not a pin. **A red name you cannot attribute at all is a defect: fix it here, do not list it.** Task 7 Step 4 requires the red set it finds to equal exactly the union of the two blocks, so an unattributed name added here defeats that check rather than passing it.

Leave `tests/cpp/pin_values.h` alone. Task 7 regenerates it in one commit.

- [ ] **Step 12: Do NOT rebuild or run the Python extension**

The same prohibition Task 3 Step 13 sets out still holds, and for the same reason: `swig/maptitude.i` still declares `OEScalarGrid*` returns against C++ that now returns `OESkewGrid*`, SWIG casts the return with a C-style cast, and a rebuilt extension is undefined behavior rather than a set of readable failures. Task 5 is the first task that may run `rebuild()` or pytest. Read Task 3 Step 13 for the generated line and the full argument.

**Measure the transient's disappearance with `ctest`.**

```bash
time ctest --test-dir build-debug --output-on-failure
```

Steps 6 and 7(c) converted the five `interpolate_density` callers — four in `src/Metric.cpp`, one in `src/DensityCalculator.cpp` — so the per-call deep copy is gone. Compare this wall time against the two numbers Task 3 Step 13 recorded (HEAD and the transient); it should be at least as fast as HEAD. Record all three in the task report — that comparison is the phase's evidence for the spec's §3.5 performance requirement, and no later task reconstructs it.

- [ ] **Step 13: Commit**

```bash
/usr/bin/sed -n '2p' python/maptitude/maptitude.py    # must read: # Version 4.5.0
git add src/Metric.cpp src/DensityCalculator.cpp include/maptitude/Metric.h \
        include/maptitude/DensityCalculator.h tests/cpp/generate_pins.cpp \
        tests/cpp/test_metric_characterization.cpp tests/cpp/test_metric_analytic.cpp \
        tests/cpp/test_density_calculator_characterization.cpp \
        tests/cpp/test_input_validation.cpp swig/maptitude.i python/maptitude/maptitude.py
git commit -m "feat: move DensityCalculator and Metric onto the skew carrier"
git status --short
```

`git status` must be clean afterwards.

---

## Task 5: SWIG bindings and the Python surface

**Risk tier:** high — the return-type typemap writes into a Python-owned OpenEye object across two SWIG runtimes; a mistake here is a memory-safety defect, not a wrong number.

**Files:**
- Modify: `swig/maptitude.i:284, 291-386, 526-534, 774-889, 1099, 1114, 1327, 1337` — **HEAD numbering; the file has shifted under all of these** (Global Constraints has the shift table, and this task's own steps shift it further). The struct bodies at `:761-769` and the forced lines at `:148`, `:844`, `:852`, `:877` were already moved by Tasks 1, 3 and 4.
- Modify: `python/maptitude/maptitude.py` (regenerated by the build; committed, not hand-edited)
- Modify: `python/maptitude/__init__.py:15`
- Modify: `tests/python/test_grid_wrapper.py` (21 lines), `test_validation.py` (17), `test_mask_typemap.py` (11), `test_wrapper_hygiene.py` (10), `test_maptitude.py` (4 + 2 subscripts at `:198-199`), `test_exceptions.py` (2)
- Modify: `benchmarks/helpers.py` (16), `benchmarks/bench_fc_density.py` (1), `benchmarks/bench_scoring.py` (1)
- Modify: `tests/data/make_test_map.py` (4) — the only file in the phase that writes a CCP4; Step 8a, not Step 8
- Modify: `README.md`

**Interfaces:**
- Consumes: every public C++ signature Tasks 1-4 produced. The SWIG interface re-declares them by hand rather than `%include`-ing the headers, so each one must be edited in `swig/maptitude.i` as well.
- Produces: the Python API surface. Function names, argument order and defaults are unchanged; the grid objects crossing the boundary become `openeye.oegrid.OESkewGrid`.

**This is the first task that may run `rebuild()` or pytest.** Tasks 3 and 4 froze the Python surface because the `.i` still declared the old carrier against migrated C++, which made a rebuilt extension undefined behavior. Steps 1-5 end that by making the `.i` consistent with the headers; **Step 6 is the first point in the whole phase at which `rebuild()` is safe**, and Step 10's Guard Malloc round trip is what proves it. The freeze lifts when the `.i` is consistent, not when this task starts: do not import `maptitude` from Steps 1-5 either.

**`swig/maptitude.i` is the largest single file in the switch** — 42 `OEScalarGrid` occurrences on 40 lines at HEAD, more than any other file in the phase. **Three are already gone by the time this task starts**: Task 3 moved `scale_map` and Task 4 moved the two `calc_grid` defaults, one occurrence each. Re-verify both numbers before starting, because a missed declaration here links cleanly and calls through the wrong signature:

```bash
git grep -c OEScalarGrid -- swig/maptitude.i          # 37 lines here; 40 at HEAD
git grep -o OEScalarGrid -- swig/maptitude.i | /usr/bin/wc -l   # 39 occurrences here; 42 at HEAD
```

If you see 40/42, Tasks 3 and 4 did not land their forced edits and the build would have failed — stop and find out why before touching anything. If you see anything other than 37/39 or 40/42, an unplanned edit happened: reconcile it before starting.

**This task's own steps move the `.i` line numbers under each other.** The numbers quoted below are the state at the *start* of this task; Step 2 inserts a whole function beside `_maptitude_wrap_as_oe_grid` and Step 5 deletes the old one, so Steps 3, 4 and 5 will each find their targets somewhere other than the quoted line. That is expected and not worth recomputing. **Locate every edit in this task by the text the step quotes, and treat the line number as a bookmark for roughly where to look.** Editing `swig/maptitude.i` by line number after Step 2 is the single most likely way to corrupt this file, and — per the mismatch table in Global Constraints — most ways of corrupting it still compile.

**Ninety lines across eleven files, plus `README.md`.** That count is the *Python* surface — `swig/maptitude.i` is separate from it. The inventory grep, for re-verification:

```bash
git grep -n "oegrid.OEScalarGrid(\|\.SetValue(\|\.GetValue(\|\.IsInGrid(\|\.ElementToSpatialCoord(\|\.GetSize()\|GetXMin()\|GetYMin()\|GetZMin()\|\.SetXMid(\|\.SetYMid(\|\.SetZMid(\|\.GetSpacing()\|OEFloatGridLinearInterpolate" -- '*.py'
```

That returns 88 lines; the two subscript expressions at `tests/python/test_maptitude.py:198-199` are the other two.

**What `OESkewGrid` does not have in Python.** Value access (`__getitem__`, `__setitem__`, `__iter__`, `GetValue`, `SetValue`, `SetAll`, `CheckValues`); containment (`IsInGrid`); index and coordinate maps (`GridIdxToElement`, `GridIdxToSpatialCoord`, `SpatialCoordToElement`, `SpatialCoordToGridIdx`, `GetXIdx`, `GetXInc`, `GetX`/`GetY`/`GetZ`); box geometry (`GetXMin`/`GetXMax` family, `SetXDim`, `SetXMid`, `IsXMidSet`); and the extents-box constructor. What survives: `GetSpacing()`, `GetXMid()`, `GetSize()`, and the `GetXDim()` family.

**Every one of those absences fails loudly, so a missed site cannot reach the end of this task in silence.** Measured against 2026.1.0 on an `OESkewGrid`: each missing method raises `AttributeError` on the attribute lookup, a subscript raises `TypeError: 'OESkewGrid' object is not subscriptable`, and the free function `oechem.OEFloatGridLinearInterpolate(skew, …)` raises `TypeError: argument 1 of type 'OESystem::OEFixedGrid< float > const &'`. There is no silent-conversion hazard on the Python side and no analogue of the `const OEScalarGrid&` typemap trap that makes the `.i` file dangerous (Global Constraints has the mismatch table; **Step 4** is where it bites).

**Pytest is the audit for the lines pytest executes, and that is not the whole surface.** `pyproject.toml:54` sets `testpaths = ["tests/python"]`, so the suite never runs `benchmarks/`, never runs `tests/data/make_test_map.py`, and cannot run `README.md`. Measured over the unsupported set at HEAD, the inventory is **40 lines, and 11 of them are on surfaces pytest does not execute** — `benchmarks/helpers.py` (9), `benchmarks/bench_fc_density.py:23` (1), `tests/data/make_test_map.py:34` (1). On those eleven a missed migration raises nothing until somebody runs a benchmark, which is exactly the silent survivor this task is supposed to prevent. So the loud-failure argument holds where it holds and a grep covers the rest: Task 7 Step 3b carries a fourth sweep over the unsupported set, and its expected-empty result is exit criterion 16. Do not treat a green pytest as evidence about the other eleven lines.

That covers sites you *miss*. It does not cover sites you translate faithfully, because two of Step 8's transforms replace an OpenEye construct with a maptitude one that is not its exact equivalent: `grid_contains` drops the outer half-spacing shell `IsInGrid` accepted, and `interpolate_density` closes the far face `OEFloatGridLinearInterpolate` left open. On those two, a correct mechanical translation can still move a result — so both are measured at their actual call sites in Step 8, and both come out inert.

### Constructing a grid in Python

**Three forms appear in the inventory, and they need three different transforms.** Counts measured at HEAD:

```bash
git grep -o "oegrid.OEScalarGrid(" -- '*.py' | /usr/bin/wc -l              # 23
git grep -o "oegrid.OEScalarGrid(" -- '*.py' README.md | /usr/bin/wc -l    # 24
```

**Form 1 — default construction, then `OEReadGrid`. Four sites:** `benchmarks/helpers.py:88`, `:170`, `python/maptitude/__init__.py:15`, `README.md:49`. **`OEReadGrid` accepts an `OESkewGrid` directly**, in both the two-argument path overload and the three-argument `oeifstream` + `OEGridFileType_CCP4` overload — measured against 2026.1.0 on `tests/data/test_map.ccp4`, both returning `True` and yielding 21³ with node 0 at `(-5, -5, -5)`. These four are a one-token change with no geometry to derive, because the read sets it. Do not apply the construct recipe to them.

Reading is carrier-independent in the values too: the same file read into an `OEScalarGrid` and into an `OESkewGrid` gives identical dims, identical `ElementToSpatialCoord` on every probed element, and **0 of 9261 values differing**. The reader does not resample onto the skew lattice.

**Form 2 — the seven-argument constructor. Two sites:** `tests/python/test_maptitude.py:189-190`. The signature is `oegrid.OEScalarGrid(xdim, ydim, zdim, xmid, ymid, zmid, spacing)`; measured, `OEScalarGrid(10, 10, 10, -5.0, -5.0, -5.0, 1.0)` gives dims 10³, mid `(-5, -5, -5)`, node 0 at `(-9.5, -9.5, -9.5)`, `GetSize()` 1000. **Its arguments already are the construct recipe's arguments**, so it maps across with no derivation: the recipe below with `nx, ny, nz = 10, 10, 10`, `sx = sy = sz = 1.0`, `mx, my, mz = -5.0, -5.0, -5.0` reproduces all four of those values exactly.

**Form 3 — the extents-box constructor. Eighteen sites, four of them degenerate.** `oegrid.OEScalarGrid(minmax, spacing)`: twelve pass a literal box, two compute one (`benchmarks/helpers.py:235`, `tests/python/test_validation.py:215`), and four pass a degenerate spacing. The fourteen non-degenerate ones derive dims and mid the way Task 3 Step 9, sub-step (d) does in C++:

```python
dim = [int((minmax[i + 3] - minmax[i]) / sp) + 1 for i in range(3)]
mid = [(minmax[i] + minmax[i + 3]) / 2.0 for i in range(3)]
```

Python's `int()` truncates toward zero, which matches the C++ `static_cast<unsigned int>` for the non-negative extents these sites pass. Measured on five boxes — `[-4,-4,-4,4,4,4]`@0.5 → 17³ and @1.0 → 9³, `[-1,-1,-1,1,1,1]`@1.0 → 3³, `[-5,-5,-5,5,5,5]`@0.5 → 21³, and the non-cubic `[-1.3,2.7,0.4,8.2,11.1,5.9]`@0.7 — **dims and mid match the scalar constructor exactly in all five**. Node *coordinates* match only to float precision (3e-15 on the unit-spacing boxes, 2.4e-7 on the 0.7-spacing one), because `OESkewGrid` derives node positions through the cell matrix rather than from the box. **An assertion comparing a rebuilt grid's coordinates against the old ones needs `1e-5`, not `==`** — the same tolerance Task 3 Step 10 uses, for the same reason.

**The four degenerate sites cannot use that derivation at all:** `tests/python/test_grid_wrapper.py:72`, `:75` pass spacing `0.0` and `:88`, `:91` pass `float("inf")`. The derivation raises `ZeroDivisionError` on the first pair and yields a 1³ grid on the second, so neither would reach the library under test. Build them with the check-3 construction Task 1 Step 1 measured instead — `SetDim` plus `SetUnitCell(0.0, ...)`, which returns `True`, leaves `GetSpacing()` at its 0.5 default, and makes `ElementToSpatialCoord` return NaN on every node.

Their expected exception changes with it. The four grids are built by two tests, and each test asserts once: `pytest.raises(RuntimeError)` at `tests/python/test_grid_wrapper.py:78` and `:94`. `combine_maps` now gates on `same_grid_geometry`, which routes through `get_grid_params`, which throws `GridError` on the first non-finite node coordinate. **`maptitude.GridError` derives from `MaptitudeError`, which derives from `Exception` — not from `RuntimeError`** — so the existing assertion would fail. Change both to `pytest.raises(maptitude.GridError)`.

**The construct recipe, measured working against 2026.1.0:**

```python
g = oegrid.OESkewGrid()
assert g.SetDim(nx, ny, nz)
assert g.SetUnitCell(nx * sx, ny * sy, nz * sz, 90.0, 90.0, 90.0, nx, ny, nz)
assert g.SetMid(mx, my, mz)
arr = oechem.OEFloatArray(g.GetSize())
for i in range(g.GetSize()):
    arr[i] = value
assert g.SetValues(arr, g.GetSize())   # SetValues(OEFloatArray, int) -> bool
values = g.GetValues()                 # a list COPY; writing to it does nothing
```

`GetValues()` returning a copy is the trap in this task: every Python site that wrote through a subscript must now build an `OEFloatArray` and call `SetValues`.

**A grid built this way must not be written to disk.** `OEWriteGrid` accepts it, returns `True`, and produces a file with the wrong origin. `tests/data/make_test_map.py` is the only site in the phase that writes one; Step 8a carries the two extra lines it needs and the measurements behind them.

- [ ] **Step 1: Add the type checker**

Task 3 Step 12 already added `class OESkewGrid;` to the `namespace OESystem` block at `:147-151`, so it should read:

```cpp
namespace OESystem {
    class OEScalarGrid;
    class OESkewGrid;
    class OERecord;
    class OEMolRecord;
}
```

Confirm that, and add it if Task 3 somehow did not. `OEScalarGrid` stays for now; **Step 5** removes it once nothing references it.

At `:284`, add alongside the existing checker:

```cpp
DEFINE_OE_TYPE_CHECKER(oeskewgrid, "openeye.oegrid", "OESkewGrid")
```

- [ ] **Step 2: Write `_maptitude_wrap_as_oe_skew_grid`**

Add beside `_maptitude_wrap_as_oe_grid` at `:291-386`. It follows the same recipe, differing only in the class name it imports and in the post-copy validation, which cannot use `OEGridSameGeometry`. The whole function, to be written out rather than cross-referenced:

```cpp
/* ---- OESkewGrid return-type helper (copy-assign into Python object) ---- */
static PyObject* _maptitude_wrap_as_oe_skew_grid(OESystem::OESkewGrid* grid) {
    if (!grid) {
        Py_RETURN_NONE;
    }
    PyObject* oegrid_mod = PyImport_ImportModule("openeye.oegrid");
    if (!oegrid_mod) {
        delete grid;
        return NULL;
    }
    PyObject* grid_cls = PyObject_GetAttrString(oegrid_mod, "OESkewGrid");
    Py_DECREF(oegrid_mod);
    if (!grid_cls) {
        delete grid;
        return NULL;
    }
    PyObject* oe_grid = PyObject_CallNoArgs(grid_cls);
    Py_DECREF(grid_cls);
    if (!oe_grid) {
        delete grid;
        return NULL;
    }
    PyObject* thisAttr = PyObject_GetAttrString(oe_grid, "this");
    if (!thisAttr) {
        PyErr_Clear();
        Py_DECREF(oe_grid);
        delete grid;
        return NULL;
    }

    /* Copy the value into the Python-side grid rather than swapping pointers.
       The grid under `thisAttr` was allocated inside OpenEye's shared library;
       deleting it here would run this module's operator delete on another
       runtime's allocation, and pointing it at our grid would then have
       OpenEye's destructor free our memory. Each allocation is released by the
       allocator that made it. (P1 Task 14.)

       Assignment, not an element loop: `oe_grid` is default-constructed above,
       so it starts 1x1x1; an element loop would copy exactly one value.
       operator= resizes the destination and copies dimensions, the unit cell,
       the space group, midpoints, title and data together.

       The out typemap is emitted outside SWIG's generated try/catch, so an
       exception here would reach CPython unhandled and abort the interpreter.
       operator= can throw std::bad_alloc during reallocation. */
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    OESystem::OESkewGrid* dest =
        reinterpret_cast<OESystem::OESkewGrid*>(swig_this->ptr);
    if (dest == NULL) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_RuntimeError,
                        "failed to access the wrapped OESkewGrid");
        return NULL;
    }
    try {
        *dest = *grid;
    } catch (const std::bad_alloc&) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        return PyErr_NoMemory();
    } catch (const std::exception& e) {
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_RuntimeError, e.what());
        return NULL;
    }

    /* Validate the copy. operator= routes through OpenEye's geometry
       setters, which reject values they cannot represent by returning false
       rather than throwing, and operator= ignores that return. The destination
       then silently keeps its default 1x1x1 geometry.

       same_grid_geometry cannot answer "different" for a 1x1x1 grid -- it
       throws, because a one-node axis has no derivable interval. That throw is
       therefore a positive detection of copy failure, not an error to pass
       through, so this block catches it and reports the copy failure. */
    bool copy_ok = false;
    std::string detail;
    try {
        copy_ok = Maptitude::same_grid_geometry(*dest, *grid) &&
                  dest->HasUnitCell() == grid->HasUnitCell() &&
                  dest->HasSpaceGroup() == grid->HasSpaceGroup() &&
                  dest->GetSize() == grid->GetSize();
        if (copy_ok && dest->HasSpaceGroup()) {
            copy_ok = dest->GetSpaceGroup() == grid->GetSpaceGroup();
        }
    } catch (const std::exception& e) {
        copy_ok = false;
        detail = e.what();
    }
    if (!copy_ok) {
        char errmsg[512];
        std::snprintf(errmsg, sizeof(errmsg),
                      "Grid geometry copy failed: source is %ux%ux%u size=%u, "
                      "destination is %ux%ux%u size=%u%s%s",
                      grid->GetXDim(), grid->GetYDim(), grid->GetZDim(), grid->GetSize(),
                      dest->GetXDim(), dest->GetYDim(), dest->GetZDim(), dest->GetSize(),
                      detail.empty() ? "" : "; ", detail.c_str());
        Py_DECREF(thisAttr);
        Py_DECREF(oe_grid);
        delete grid;
        PyErr_SetString(PyExc_RuntimeError, errmsg);
        return NULL;
    }

    /* We own `grid`; the Python object owns `dest` and always has. */
    delete grid;
    Py_DECREF(thisAttr);
    return oe_grid;
}
```

`same_grid_geometry` already compares the six cell parameters when both grids have a cell, so this does not repeat that.

- [ ] **Step 3: Move the typemap instantiations**

At `:526-534`:

```cpp
// ---- Grid (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OESkewGrid, _maptitude_is_oeskewgrid, "Expected OESkewGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OESkewGrid, _maptitude_is_oeskewgrid, "Expected OESkewGrid or None.")

// OESkewGrid return-type typemap (wraps C++ grid as native openeye.oegrid object)
%typemap(out) OESystem::OESkewGrid* {
    $result = _maptitude_wrap_as_oe_skew_grid($1);
    if (!$result) SWIG_fail;
}
```

- [ ] **Step 4: Move the re-declared signatures and docstrings**

The two hand-declared structs are already done: Task 1 Step 6 replaced `GridParams`'s scalar `spacing` field with the three per-axis ones and added `UnitCellParams` beside it, because the generated field accessors are a hard compile error and Task 1 could not otherwise build. Confirm both are present and correct before going further; do not rewrite them.

The signatures are the opposite case. Do not work from the HEAD line numbers here — enumerate what is actually left:

```bash
git grep -n OEScalarGrid -- swig/maptitude.i
```

Every line that prints is one to change, and the list is complete by construction: the four Tasks 3 and 4 already moved (the two `calc_grid` defaults under `rscc` and `rsr`, `scale_map`'s parameter, and the forward declaration at `:148`) no longer match, and Task 1's struct block never did. Work down the printed list, changing each `OESystem::OEScalarGrid` to `OESystem::OESkewGrid`, and re-run the grep after — the count must fall to zero except for the forward declaration and the `_maptitude_wrap_as_oe_grid` machinery, which Step 5 deletes. Every remaining one is a `const OEScalarGrid&` parameter or an `OEScalarGrid*` return, and those are exactly the two forms that compile silently against the migrated C++ (Global Constraints has the table). **Nothing here will fail to build if you miss a line, and nothing will fail to build if you get one wrong.** The declarations must match Tasks 1-4's headers exactly; verify by reading the headers, not by rebuilding. **Step 5's grep** (`git grep -n OEScalarGrid -- swig/`, which must be empty) is the only mechanical check on this step, and it catches a *missed* line, never a *wrong* one.

Four of the lines the grep prints are docstrings rather than declarations, and they need the same rename. At HEAD they are `:1099`, `:1114`, `:1327` and `:1337`; find them by their text, which is unique to each:

```
    :param obs_grid: Observed electron density grid (OEScalarGrid).
    :returns: OEScalarGrid with computed model density.
    :returns: New OEScalarGrid with combined values.
    :returns: New OEScalarGrid with calculated density.
```

Then add the new free functions, in the same block and matching its style:

```cpp
UnitCellParams get_unit_cell(const OESystem::OESkewGrid& grid);
bool grid_contains(const GridParams& gp, double x, double y, double z);
bool same_grid_geometry(const OESystem::OESkewGrid& lhs,
                        const OESystem::OESkewGrid& rhs,
                        double tol = 1e-6);
```

`get_unit_cell` is **required**, not optional: Task 6's gemmi control calls `maptitude.get_unit_cell` and will fail to import it otherwise. `grid_contains` and `same_grid_geometry` are exposed because they are the Python-visible replacements for `IsInGrid` and `OEGridSameGeometry`, both of which `OESkewGrid` lacks.

`grid_bounds`, `grid_fractional_index` and `grid_node_origin` are **not** exposed. Each returns its result through three `double&` out-parameters, which needs an `%apply` block or an output typemap to be usable from Python, and no caller in this phase needs them there. Leaving them out of the interface is the choice; do not add a half-working binding.

**`interpolate_density_at` is not exposed either** — a raw `const float*` has no sensible typemap.

Add four new names to the re-export lists in `python/maptitude/__init__.py` — the struct `UnitCellParams` and the functions `get_unit_cell`, `grid_contains` and `same_grid_geometry`. `GridParams` and `get_grid_params` are already there (`:578`, `:601`, `:673`, `:684`) and only change shape, not name; do not re-add them. Put the new entries beside those four, in both the import block and `__all__`, following their style.

- [ ] **Step 5: Delete the old machinery**

Remove `_maptitude_wrap_as_oe_grid` entirely, remove `DEFINE_OE_TYPE_CHECKER(oescalargrid, …)`, and remove `class OEScalarGrid;` from the forward-declaration block. Verify:

```bash
git grep -n OEScalarGrid -- swig/
```

Expected: no output.

- [ ] **Step 6: Rebuild and regenerate the proxy**

```bash
touch swig/maptitude.i
cmake --build build-debug -j
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
touch swig/maptitude.i && cmake --build build-debug -j
/usr/bin/sed -n '2p' python/maptitude/maptitude.py
```

The last command must print `# Version 4.5.0`. `python/maptitude/maptitude.py` is generated into the tracked source tree, so it is a deliverable of this task, not a build artifact to ignore.

- [ ] **Step 7: Move `python/maptitude/__init__.py`**

One reference, `obs_grid = oegrid.OEScalarGrid()` at `:15`. This is **Form 1** — the next line reads into it — so it becomes a bare `oegrid.OESkewGrid()` and nothing else. Do not apply the construct recipe: any geometry set here is overwritten by the read.

While in this docstring, fix the line under it. `:16` reads `oegrid.OEReadGrid(obs_grid, "2fofc.map")`, and that argument order does not exist — measured, it raises `TypeError: Wrong number or type of arguments for overloaded function 'OEReadGrid'` for **both** carriers, so the sample is already broken at HEAD and this phase did not break it. The working two-argument form is `OEReadGrid(path, grid)`. Correct the order rather than carrying a broken example onto the new carrier. `README.md:50` has the identical defect (Step 11).

- [ ] **Step 8: Move the Python tests**

Work file by file, largest first. The seven recurring transforms:

*Construction* — **follow "Constructing a grid in Python" in this task's preamble; do not improvise from the recipe alone.** There are 23 construction sites in `*.py`, in three forms that transform three different ways: four are a default construction feeding `OEReadGrid` (a one-token change — `OEReadGrid` takes an `OESkewGrid`), two are the seven-argument form (a direct argument mapping, no derivation), and eighteen are the extents-box form (the Python dims/mid derivation, of which four pass a degenerate spacing and instead need the check-3 construction plus a changed expected exception). The preamble has the per-site addresses and the measurements. `tests/data/make_test_map.py` constructs too, but it writes the result to disk and needs two lines the recipe does not carry — Step 8a covers it.

*Writing values* — a `grid[i] = v` subscript or `SetValue` call becomes an `OEFloatArray` fill plus one `SetValues`. Build the array once outside the loop.

*Reading values* — `grid[i]` or `GetValue` becomes one `values = grid.GetValues()` outside the loop, then `values[i]`. Never call `GetValues()` inside a loop; it copies the whole grid each time.

*Containment* — two `.IsInGrid(` calls, both in `tests/python/test_validation.py`: `:306` (`test_grid_covers_structure`) and `:537` (`test_grid_covers_all_atoms`). Each becomes `maptitude.grid_contains(gp, x, y, z)` with `gp = maptitude.get_grid_params(grid)` hoisted above the atom loop — not recomputed per atom. Keep the assertion messages; only the predicate changes.

**This is the one Python transform that changes what an assertion means.** `grid_contains` is the narrower predicate: it drops the outer half-spacing shell that `IsInGrid` accepted (attribution 2). Both sites assert that *every* atom of a real structure is inside the grid, so an atom sitting in that shell would turn a passing assertion into a failing one. Measured against 2026.1.0, loading each grid exactly as the test does, none is close:

| site | structure / map | atoms | worst margin to the `grid_contains` hull | shell width |
|---|---|---|---|---|
| `:306` | `390_7cec_A100` / `390_emd_30342_A_z4.mrc` via `load_mrc_grid` | 100, all | `16.65` nodes = `18.53` Å | `0.56` Å |
| `:537` | `1d26` via `load_ccp4_grid` + `_wrap_and_pad_grid` | 190 heavy | `2.93` nodes = `2.64` Å | `0.45` Å |
| `:537` | `3q9g`, same path | 115 heavy | `2.80` nodes = `2.56` Å | `0.46` Å |
| `:537` | `340d`, same path | 182 heavy | `3.98` nodes = `2.78` Å | `0.35` Å |

Both predicates accept every atom at all four sites, and the tightest margin is 5.6× the shell it loses. The `:537` margins are structural rather than lucky: `_wrap_and_pad_grid` pads by `3.0` Å per side, and both of its branches keep the atoms that far in — the early return fires exactly when every heavy atom is already `3.0` Å inside the source grid's own hull, and the padded branch builds the box at `[min - 3.0, max + 3.0]` and loses under one spacing of that to the constructor's node-lattice truncation. Neither statement depends on which hull the helper measures against, so the re-anchoring later in this step does not disturb them; measured, all three padded grids keep their dimensions and their origin across it. The `:306` margin has no such guarantee — it is a raw EM map with a corrected origin and no padding step — so there the 18.5 Å is a property of that asset, and re-measure if the asset is ever replaced.

Measure with the grids the tests build, not the raw files. Loading `390_emd_30342_A_z4.mrc` without `load_mrc_grid`'s `ORIGIN` correction, or the `_2fofc.ccp4` maps without `_wrap_and_pad_grid`, reports every atom outside the grid under *both* predicates — a result the green baseline immediately contradicts.

*Geometry* — fifteen `GetXMin()`/`GetYMin()`/`GetZMin()` reads, on thirteen lines across two files. The two counts differ because `benchmarks/helpers.py:224` packs all three getters onto one line; `git grep -n` counts lines, so use both forms:

```bash
git grep -n "GetXMin()\|GetYMin()\|GetZMin()" -- '*.py'          # 13 lines
git grep -o "GetXMin()\|GetYMin()\|GetZMin()" -- '*.py' | /usr/bin/wc -l   # 15 occurrences
```

`benchmarks/helpers.py:203-205,224` and `tests/python/test_validation.py:163-165,189-191,216-218`. They split into two shapes, and neither needs a new binding:

- **Six are the midpoint idiom** `GetXMin() + (GetXDim() - 1) * sp / 2.0` (`helpers.py:203-205`, `test_validation.py:163-165`) — six occurrences on six lines. `OESkewGrid` has `GetXMid()`/`GetYMid()`/`GetZMid()`, so each becomes a single getter call. **These six lines are the Python copy of `src/GridOps.cpp:140-142`, and they get the same half-spacing correction Task 3 Step 9(b) already made there — a fix, not a translation:** `GetXMin()` is the box edge, so `GetXMin() + (n-1)*sp/2` equals `GetXMid() - sp/2`, and the old Python aimed the centroid half a spacing low on every axis exactly as the old C++ did. Write `GetXMid()` — the correct centre — and do not reproduce the offset to preserve the old number.

  All six feed one consumer, `round((mid - centroid) / cell) * cell`, so the correction only matters if it flips a rounding boundary. Measured on the three committed structures it does not: across all nine axes the rounded multiple is unchanged. Half a spacing is between `0.008` and `0.019` cell units depending on the axis, and no axis comes within ten of its own half-spacing of a `.5` boundary — the tightest is `3q9g` x at `0.137` cell units against that axis's `0.0139`, a ratio of `9.9`, and the other eight all exceed `21`. The shift these lines compute is therefore identical before and after, and no Task 6 validation number moves because of them.
- **Nine are a bare box minimum**, on seven lines (`test_validation.py:189-191,216-218` — one each; `helpers.py:224` — three on the one line). Each becomes a bare `gp.x_origin` and siblings, where `gp = maptitude.get_grid_params(grid)` is hoisted once per function. **Write `gp.x_origin`. Do not write `gp.x_origin - gp.x_spacing / 2.0` to hold the old number still.** This is a fix, like the midpoint idiom above, not a translation.

  All nine live in the two copies of the wrap-and-pad helper, and they are line-for-line transcriptions of the two C++ blocks Task 3 is re-anchoring. `test_validation.py:189-191` and `helpers.py:224` feed the `needs_pad` comparison against the atom extremes — the Python copy of `src/GridOps.cpp:178-183`, Step 9 sub-step **(c)**. `test_validation.py:216-218` and the same `helpers.py:224` triple feed the periodic wrap `origin + ((x - origin) % cell)` — the copy of `src/GridOps.cpp:202-204`, Step 9 sub-step **(e)**. The spec's §3.3 table (`:405`, `:408`) moves both C++ sites to the node origin; leaving the Python copies on the box edge would make `Maptitude::wrap_and_pad_grid` and the Python `_wrap_and_pad_grid` compute measurably different padded grids from the same inputs, which is a trap for whoever deduplicates them in the map I/O phase.

  The derived maxima need no separate edit. Both files write `grid_xmax = grid_xmin + (GetXDim() - 1) * sp` in terms of the min they just read, so replacing the min moves *both* ends of the comparison window up by half a spacing — which is the node hull, and is the whole correction. In `helpers.py:224` one triple feeds both consumers, so there is no way to move the wrap there without moving `needs_pad` too; do not try to split them in `test_validation.py` either.

  Measured on the three committed structures, and the branch does not flip: `needs_pad` is true on all three before and after, and each padded grid keeps its dimensions and its origin. What changes is the values — **1 932 of 32 928** on `1d26`, **525 of 18 375** on `3q9g`, **0 of 66 096** on `340d` — every one of them from the `0.0` default to real density, none the reverse. Moving both sites gives numbers identical to moving only the wrap, to every digit: the `needs_pad` half-spacing is inert here, and it is the wrap that carries the change.

  Nothing in the suite is pinned to these numbers, so a wrong anchor here fails silently. The check is the table below, which is what Task 6's published-value comparisons look like after the move. Only `1d26`'s overall pair moves materially, and both move toward the published values:

| assertion | structure | box edge | node origin | bound | margin after |
|---|---|---|---|---|---|
| overall RSCC | `1d26` | `0.910518` | `0.938026` | `> 0.85` | `+0.0880` |
| overall RSCC | `3q9g` | `0.945156` | `0.945192` | `> 0.85` | `+0.0952` |
| overall RSCC | `340d` | `0.929775` | `0.929775` | `> 0.85` | `+0.0798` |
| overall RSR | `1d26` | `0.174186` | `0.150696` | `< 0.25` | `+0.0993` |
| overall RSR | `3q9g` | `0.117118` | `0.116074` | `< 0.25` | `+0.1339` |
| overall RSR | `340d` | `0.119451` | `0.119451` | `< 0.25` | `+0.1305` |

  The seven per-ligand comparisons move too, and **the only ones exactly unchanged are `340d`'s two** — which is what the value counts predict, since `340d` is the asset where 0 of 66 096 values differ. Five of seven move on both metrics. The RSCC moves are all in the ninth decimal or beyond, so every ligand RSCC is unchanged at the three digits the published table carries; the RSR moves land in the third and fourth decimal places — five to seven orders larger than the RSCC moves — and **three of the five movers are visible at those same three digits**: `1d26 G31:5` `0.116` → `0.111`, `3q9g 4BF:5` `0.084` → `0.083`, `3q9g HAO:7` `0.084` → `0.085`. The other two round to the same three digits either way. Neither metric is bit-identical — do not write an equality assertion against a stored double anywhere in this class:

| structure | ligand | RSCC before → after | RSCC delta | RSR before → after | RSR delta |
|---|---|---|---|---|---|
| `1d26` | `G31:5` | `0.9671000101213987` → `0.9671000093104449` | `-8.11e-10` | `0.11591809913093411` → `0.11147021117855244` | `-4.45e-3` |
| `3q9g` | `4BF:5` | `0.9723698429398431` → `0.9723698429225457` | `-1.73e-11` | `0.08370757291047522` → `0.08345799236378557` | `-2.50e-4` |
| `3q9g` | `ORN:6` | `0.9600406937252416` → `0.9600406928579198` | `-8.67e-10` | `0.07275561295744594` → `0.07258562083620916` | `-1.70e-4` |
| `3q9g` | `HAO:7` | `0.970432132380284` → `0.9704321319987398` | `-3.82e-10` | `0.08437679313047858` → `0.08470985726086255` | `+3.33e-4` |
| `3q9g` | `ORN:10` | `0.9606626553339115` → `0.9606626543118985` | `-1.02e-9` | `0.08137093302302231` → `0.08148766369744173` | `+1.17e-4` |
| `340d` | `5CM:2` | `0.9037632517719064` — exact | `0` | `0.12099912448374835` — exact | `0` |
| `340d` | `5CM:4` | `0.9693526025961748` — exact | `0` | `0.08354454236924731` — exact | `0` |

  The largest ligand move in the class is `1d26 G31:5`'s RSR, `0.115918` → `0.111470`. The `3q9g` ordering assertion (`4BF > min(ORN6, ORN10)`) survives: the gap is `+0.0123291492` before and `+0.0123291501` after, and the three RSCCs that determine it move by at most `1.1e-9`.

  The tightest surviving margin in the whole class is `+0.0308` — `340d 5CM:2` RSCC against its published `0.973`, tolerance `0.10` — and the anchor does not move it at all. `pytest tests/python/test_validation.py` is **`24 passed`** with the move in place, the same count as at HEAD.

`grid_bounds` and `grid_node_origin` are deliberately not bound (Step 4), so do not reach for them here.

*Spacing* — there are **six `GetSpacing()` reads on five lines** — `benchmarks/helpers.py:93,190`, `tests/python/test_validation.py:147`, `benchmarks/bench_scoring.py:60` are one each, and `tests/python/test_grid_wrapper.py:51` carries two. (`git grep -c` reports 5, `git grep -o … | /usr/bin/wc -l` reports 6; both are right about different things.) The four single reads become `maptitude.get_grid_params(grid).x_spacing` and siblings. `test_grid_wrapper.py:51` compares two grids' spacing and should become a `maptitude.same_grid_geometry(result, a)` assertion instead — it is the one site where the scalar comparison was the whole point, and per-axis equality is what it meant.

`benchmarks/helpers.py:94-96` are three separate midpoint setters that collapse onto one `SetMid(mx, my, mz)`.

*Interpolation* — two `OEFloatGridLinearInterpolate` calls in `*.py`, not one: `benchmarks/helpers.py:242` and `tests/python/test_validation.py:225`. They are the same statement in the two copies of the wrap-and-pad helper. Both become `maptitude.interpolate_density`, whose signature `(grid, x, y, z, default_value=0.0)` already matches the OpenEye call argument for argument, so each is a name change with the arguments left alone.

The two functions do not agree everywhere — `interpolate_density` closes the far face that OpenEye leaves open, so a point at `f == n-1` on some axis stops returning the default and starts returning the blend (attribution 3; the bucket table is Task 4's `:2259`). In this loop that difference is unreachable, under either anchor. The wrapped coordinate is `origin + ((x - origin) % cell)`, and `%` yields a half-open range, so the far-face index is never attained: measured across all three committed structures, of the 117 399 padded points sampled, **`0` land on the far face** — `0` with the box-edge anchor this step replaces, and `0` with the node origin it installs. Every point OpenEye refuses instead sits in the outer half-spacing shell, where both implementations return the default; the refusal count is `1 932` / `525` / `1 224` before the anchor move and `0` / `0` / `1 224` after it. So the interpolation swap is value-identical on its own, and the movement in the table above is entirely the anchor's. Change one thing at a time if you want to see that for yourself.

- [ ] **Step 8a: Move `tests/data/make_test_map.py`, and leave the committed asset alone**

This is the only file in the phase that writes a CCP4, and the write path has a defect the construct recipe does not expose. Measured against 2026.1.0:

**`OEWriteGrid` on a recipe-built grid returns `True` and writes an origin one node too high** — `NCSTART = node0 / spacing + 1`. Confirmed on five geometries (21³@0.5, 20³@0.5, 21³@1.0, 11³@0.25, 33³@2.0); each read back with its origin off by exactly one node interval and its values shifted one node on every axis. A grid that came from `OEReadGrid` does not have the defect — it writes its origin exactly, even after `SetMid` moves it — which is why a read/write round trip never shows this.

Two lines fix it, and both are needed:

```python
assert g.SetUnitCell(2 * nx * sx, 2 * ny * sy, 2 * nz * sz, 90.0, 90.0, 90.0,
                     2 * nx, 2 * ny, 2 * nz)   # doubled cell, unchanged spacing
assert g.SetSpaceGroup(1)                      # P1
```

- **`SetSpaceGroup` fixes the origin.** With no space group the writer emits `node0 / spacing + 1`; with one it emits the exact index. Measured on 21³@0.5 and 11³@0.25.
- **The doubled cell preserves the dims.** Once a space group is set the writer emits the grid's own unit cell instead of a synthesized one, and the reader re-expands a map whose `NC` equals its `MX` by one node per axis — 21³ in, 22³ out. Doubling both the cell edge and its division count keeps `MX = 2 * NC`, which is the header the scalar writer produces anyway.

**Neither line changes the grid in memory.** `GetSpacing()`, `GetMid()` and `ElementToSpatialCoord` are identical under both cell conventions, and `get_grid_params` derives spacing from node coordinates rather than from the cell, so nothing downstream can distinguish them. Use the doubled form only where a grid is written.

With both lines the round trip is exact, and better than the path being replaced. On one high-frequency field written and read back: worst absolute value difference **`0` for the skew path against `0.00264` for the scalar path this script uses today**, with dims, spacing and node 0 all preserved. The file the skew path writes also reads back correctly as an `OEScalarGrid`.

**Do not rerun the script.** The committed `tests/data/test_map.ccp4` is exactly reproducible from the script as it stands — regenerating it today reproduces all 9261 values with zero difference. The migrated script does *not* reproduce it: values differ by up to `8.4e-06`, because the skew write path is the more faithful one (`2.0e-08` from the analytic Gaussian against the scalar path's `8.4e-06`). Nothing would break if it were regenerated — `tests/cpp/test_grid_io.cpp` is the only consumer, it pins geometry exactly but bounds the payload (`EXPECT_FLOAT_EQ(grid[4630], 1.0f)`, `0 < grid[0] < 1e-9`, all 9261 positive), and no pin in `tests/cpp/pin_values.h` reads the map at all. But a regenerated binary asset is a change this phase does not need, and Tasks 5 and 6 cannot run `ctest` to verify one. Migrate the script; leave the `.ccp4` untouched.

That leaves script and asset deliberately divergent, so **correct the module docstring**, which currently claims regeneration differs only in "2 bytes in the CCP4 EXTRA field". After this task that is false: rerunning changes the whole density region by up to `8.4e-06`. Say so, and say the committed asset came from the pre-carrier scalar path.

Verify:

```bash
git grep -n "OEScalarGrid\|SetValue(" -- tests/data/make_test_map.py
git status --short tests/data/test_map.ccp4
```

Both must print nothing. The second is the guard that the asset was not regenerated.

- [ ] **Step 9: Run the Python suite**

```bash
.venv/bin/python -m pytest tests/python -q
```

Expected: 114 passed. Any Python assertion that moves numerically needs the same attribution treatment as Task 4 Step 11.

- [ ] **Step 10: Run the Guard Malloc round trip**

The typemap writes into a Python-owned OpenEye object across two SWIG runtimes; a heap-corruption bug there is silent under a normal allocator. This was clean at phase start (6 passed, 0.16s):

```bash
DYLD_INSERT_LIBRARIES=/usr/lib/libgmalloc.dylib \
  .venv/bin/python -m pytest tests/python/test_grid_wrapper.py -q
```

Expected: 6 passed, no `malloc` diagnostics. A crash here is a blocking finding.

- [ ] **Step 11: Update `README.md`**

Find and update every `OEScalarGrid` mention and every code sample that constructs or subscripts a grid. Verify:

```bash
git grep -n OEScalarGrid -- README.md
```

Expected: no output. There is exactly one hit at HEAD — `README.md:49`, `obs_grid = oegrid.OEScalarGrid()`, inside a usage sample — and it is **Form 1**: the next line reads into it, so it becomes a bare `oegrid.OESkewGrid()`, not the construct recipe. `README.md:50` carries the same pre-existing defect Step 7 describes — `OEReadGrid(obs_grid, "2fofc.map")` is an argument order that raises `TypeError` on both carriers — so correct it to `OEReadGrid("2fofc.map", obs_grid)` here too. Do not leave a "historical" mention behind: the phase's history belongs in the CHANGELOG, which Task 7 Step 8 writes. Task 7 Step 3b re-runs this grep as exit criterion 16 and treats any survivor as a defect.

- [ ] **Step 12: Commit**

```bash
git add swig/maptitude.i python/maptitude/__init__.py python/maptitude/maptitude.py \
        tests/python benchmarks tests/data/make_test_map.py README.md
git commit -m "feat: move the Python bindings onto the skew carrier"
```

---

## Task 6: Independent index-correspondence validation against gemmi

**Risk tier:** standard — a new test file and one dependency; no library code changes.

**Files:**
- Create: `tests/python/test_gemmi_control.py`
- Modify: `pyproject.toml:32-33`

**Interfaces:**
- Consumes: `maptitude.get_grid_params` and `maptitude.get_unit_cell`, both exposed by Task 5 Step 4. `get_unit_cell` is not optional — `OESkewGrid.GetUnitCell` takes six `float&` out-parameters and OpenEye ships **no Python typemap for them**, so `oe.GetUnitCell(...)` raises `TypeError` from Python however you pass the arguments (measured against 2026.1.0: `OEDoubleArray`, `[0.0]` and bare `0.0` all fail). maptitude's binding is the only route to a skew grid's cell in Python.
- Produces: nothing other tasks consume.

**Why this exists.** Every check so far compares maptitude against OpenEye or against its own pins. `gemmi` is an independent CCP4/MRC reader, so it is the only thing in the phase that can catch a shared misreading of the format — an axis transposition, an off-by-one in the closing plane, or a misplaced node origin.

**Four assets, not five.** `tests/data/test_map.ccp4` is deliberately excluded (§4.5): its header `NX` is 21 while `MX` is 42 and its `NxSTART` is `(-10, -10, -10)`, so it is a sub-block of a larger sampled cell rather than a whole one, and the `dims == gemmi_dims + 1` relation that holds on the four real assets does not hold for it. It is the isotropic-invariance fixture of §4.2, not a faithfulness fixture. Do not add it back.

- [ ] **Step 1: Add the dependency**

At `pyproject.toml:32-33`, append `gemmi>=0.7.5` to the `dev` extra:

```toml
dev = ["pytest>=7.0", "vrzn>=0.1.0", "gemmi>=0.7.5"]
```

```bash
uv pip install --python .venv/bin/python 'gemmi>=0.7.5'
```

**Floor it, do not leave it bare.** Step 2's gemmi-side expectations were all read out of gemmi **0.7.5**, and one of its assertions is a statement about that version's behavior rather than about the file on disk: `test_neither_reader_applies_the_origin_record` asserts `FloatGrid.get_position(0, 0, 0) == (0, 0, 0)` on a map whose `ORIGIN` record is nonzero — true only because 0.7.5 does not apply the record. The same test reaches `ORIGIN` as `header_float(50..52)` because 0.7.5 offers no other route to it. A gemmi that behaved differently on either point would fail a test that is correct, and a bare `gemmi` lets `uv` resolve to one. `>=0.7.5` matches the floor style `pyproject.toml` already uses for `pytest>=7.0`. Do not pin it exactly: the control is worth having because it is an outside opinion, and an `==` pin freezes that opinion at the moment maptitude was written, so an upstream correction can never contradict us.

- [ ] **Step 2: Write the control**

Create `tests/python/test_gemmi_control.py`:

Every number in the file below was measured against `gemmi` 0.7.5 and OpenEye 2026.1.0 while the plan was written. They are expected values, not guesses — a failure is a finding about the reader, not a number to adjust.

**`import gemmi`, never `pytest.importorskip("gemmi")`.** `importorskip` would turn an absent reader into a skip, and a skip contributes nothing to a failure count — so the module could stop running entirely and every zero-failure check in the phase would stay green. That matters more here than anywhere else in the plan: this is the only test that can catch maptitude and OpenEye being wrong *together*, which is exactly the failure a suite of self-comparisons cannot see. Step 1 makes `gemmi` a declared dev dependency, so its absence is a broken environment rather than a supported configuration — let it surface as a collection error. Exit criteria 2 and 6 name expected counts for the same reason; the plain import is what makes those counts reachable. The module imports OpenEye plainly too, and guarding only gemmi would have been backwards: OpenEye is the licensed dependency, gemmi the `pip`-installable one.

```python
"""Independent index-correspondence control for the map readers.

Every other check in this phase compares maptitude against OpenEye or against
its own pins, so a shared misreading of CCP4/MRC would pass all of them. gemmi
is an unrelated reader; agreeing with it node for node is the evidence that the
grid maptitude scores against is the grid on disk.

tests/data/test_map.ccp4 is deliberately not covered here. Its header NX (21)
and MX (42) differ and its NxSTART is (-10, -10, -10): it is a sub-block of a
larger sampled cell, so the dims relation asserted below does not apply to it.
It is the isotropic-invariance fixture of the carrier phase, not a faithfulness
fixture.
"""

import gemmi
import pytest
from openeye import oegrid

import maptitude

ASSETS = "tests/assets/mapq"

# (asset, gemmi dims, OpenEye dims, cell a/b/c/alpha/beta/gamma). OpenEye
# appends a closing plane on every axis, so its dims are gemmi's plus one on
# each; the appended plane is a byte copy of plane 0, the periodic image.
CASES = [
    ("1d26_2fofc.ccp4", (48, 48, 24), (49, 49, 25),
     (43.3, 43.3, 24.52, 90.0, 90.0, 90.0)),
    ("340d_2fofc.ccp4", (60, 60, 36), (61, 61, 37),
     (43.18, 43.18, 25.12, 90.0, 90.0, 90.0)),
    ("3q9g_2fofc.ccp4", (36, 36, 60), (37, 37, 61),
     (32.867, 32.867, 55.413, 90.0, 90.0, 90.0)),
    ("390_emd_30342_A_z4.mrc", (89, 81, 63), (90, 82, 64),
     (99.05701, 90.15301, 70.119, 90.0, 90.0, 90.0)),
]


def read_both(name):
    path = f"{ASSETS}/{name}"
    g = gemmi.read_ccp4_map(path)
    oe = oegrid.OESkewGrid()
    assert oegrid.OEReadGrid(path, oe), f"OEReadGrid failed on {name}"
    return g, oe


@pytest.mark.parametrize("name,gemmi_dims,oe_dims,cell", CASES)
def test_dimensions_differ_by_exactly_the_closing_plane(name, gemmi_dims, oe_dims, cell):
    """KNOWN GAP, closed by the map I/O phase.

    OpenEye returns one node more per axis than the payload stores. Asserting
    the difference exactly, rather than asserting equality and tolerating a
    failure, makes this an executable statement of what the map I/O phase owes.
    That phase replaces the reader and this assertion is expected to change
    with it.
    """
    g, oe = read_both(name)
    assert (g.grid.nu, g.grid.nv, g.grid.nw) == gemmi_dims
    assert (oe.GetXDim(), oe.GetYDim(), oe.GetZDim()) == oe_dims
    assert oe_dims == tuple(n + 1 for n in gemmi_dims)


@pytest.mark.parametrize("name,gemmi_dims,oe_dims,cell", CASES)
def test_per_axis_spacing_matches_gemmi(name, gemmi_dims, oe_dims, cell):
    """maptitude's walked spacing is gemmi's cell edge over its node count.

    This is the check the whole phase exists for: a scalar carrier could not
    represent 1d26's (0.902083, 0.902083, 1.021667) without resampling one axis.
    """
    g, oe = read_both(name)
    gp = maptitude.get_grid_params(oe)
    uc = g.grid.unit_cell

    assert gp.x_spacing == pytest.approx(uc.a / g.grid.nu, rel=1e-6)
    assert gp.y_spacing == pytest.approx(uc.b / g.grid.nv, rel=1e-6)
    assert gp.z_spacing == pytest.approx(uc.c / g.grid.nw, rel=1e-6)


@pytest.mark.parametrize("name,gemmi_dims,oe_dims,cell", CASES)
def test_unit_cell_matches_gemmi(name, gemmi_dims, oe_dims, cell):
    g, oe = read_both(name)
    uc = g.grid.unit_cell
    assert (uc.a, uc.b, uc.c) == pytest.approx(cell[:3], rel=1e-6)
    assert (uc.alpha, uc.beta, uc.gamma) == pytest.approx(cell[3:], rel=1e-6)

    mine = maptitude.get_unit_cell(oe)
    assert (mine.a, mine.b, mine.c) == pytest.approx(cell[:3], rel=1e-5)
    assert (mine.alpha, mine.beta, mine.gamma) == pytest.approx(cell[3:], rel=1e-5)


@pytest.mark.parametrize("name,gemmi_dims,oe_dims,cell", CASES)
def test_values_agree_node_for_node(name, gemmi_dims, oe_dims, cell):
    g, oe = read_both(name)
    values = oe.GetValues()
    nx, ny, _ = oe_dims

    # Exact float equality: both readers decode the same IEEE-754 words, so any
    # difference is a decode or an index error, not rounding. The comparison
    # runs over the shared payload block [0,NX) x [0,NY) x [0,NZ) and nowhere
    # else -- OpenEye's appended planes have no gemmi counterpart. The strides
    # are literals so a failure is reproducible.
    for iw in range(0, gemmi_dims[2], 7):
        for iv in range(0, gemmi_dims[1], 5):
            for iu in range(0, gemmi_dims[0], 3):
                el = iw * nx * ny + iv * nx + iu
                assert values[el] == g.grid.get_value(iu, iv, iw), (
                    f"{name} disagrees at ({iu}, {iv}, {iw})"
                )


@pytest.mark.parametrize("name,gemmi_dims,oe_dims,cell", CASES)
def test_the_closing_plane_repeats_the_first_on_every_axis(name, gemmi_dims, oe_dims, cell):
    """A statement about OpenEye's reader convention, not about density.

    Plane NX has no gemmi counterpart, so it cannot be compared across readers;
    what can be checked is that it is the periodic image of plane 0.
    """
    _, oe = read_both(name)
    values = oe.GetValues()
    nx, ny, nz = oe_dims

    for iz in range(0, nz, 11):
        for iy in range(0, ny, 9):
            base = iz * nx * ny + iy * nx
            assert values[base + nx - 1] == values[base], (
                f"{name} x closing plane differs at ({iy}, {iz})"
            )
    for iz in range(0, nz, 11):
        for ix in range(0, nx, 9):
            plane = iz * nx * ny
            assert values[plane + (ny - 1) * nx + ix] == values[plane + ix], (
                f"{name} y closing plane differs at ({ix}, {iz})"
            )
    for iy in range(0, ny, 11):
        for ix in range(0, nx, 9):
            row = iy * nx + ix
            assert values[(nz - 1) * nx * ny + row] == values[row], (
                f"{name} z closing plane differs at ({ix}, {iy})"
            )


def test_neither_reader_applies_the_origin_record():
    """KNOWN GAP, closed by the map I/O phase.

    390_emd_30342_A_z4.mrc is the only asset carrying a nonzero ORIGIN record
    (header words 50-52). Measured against gemmi 0.7.5 and OpenEye 2026.1.0,
    BOTH readers ignore it and place node 0 at the coordinate origin, so the
    two agree with each other while both sit below the map's true position by
    exactly ORIGIN. Agreement here is therefore not evidence of correctness --
    it is a shared gap, recorded so the map I/O phase has an executable
    statement of what it must change.
    """
    origin = (145.825, 112.825, 120.517)
    g, oe = read_both("390_emd_30342_A_z4.mrc")

    assert [g.header_float(i) for i in (50, 51, 52)] == pytest.approx(origin, abs=1e-3)

    gemmi_node0 = g.grid.get_position(0, 0, 0)
    assert (gemmi_node0.x, gemmi_node0.y, gemmi_node0.z) == pytest.approx(
        (0.0, 0.0, 0.0), abs=1e-6
    )

    gp = maptitude.get_grid_params(oe)
    assert (gp.x_origin, gp.y_origin, gp.z_origin) == pytest.approx(
        (gemmi_node0.x, gemmi_node0.y, gemmi_node0.z), abs=1e-3
    )
```

**One deviation from the spec, deliberate and measured.** §4.5:1458-1462 and 1488-1491 state that OpenEye drops the `ORIGIN` record while gemmi reports it, and specify the assertion `oe_node0 == gemmi_node0 - ORIGIN`. That is wrong: `gemmi.FloatGrid.get_position` does not apply `ORIGIN` either, and both readers return `(0, 0, 0)` for node 0 on this asset (measured — `Ccp4Map` has no `get_origin` accessor at all in gemmi 0.7.5; the record is reachable only as `header_float(50..52)`). Writing the spec's assertion would produce a test that fails on a correct implementation. The test above asserts the measured truth instead, and labels it as the *shared* gap it is. Report this deviation in the task report so the map I/O phase's spec inherits the corrected fact.

- [ ] **Step 3: Run it**

```bash
.venv/bin/python -m pytest tests/python/test_gemmi_control.py -v
```

Expected: **`21 passed`** — five parametrized tests over the four assets, plus `test_neither_reader_applies_the_origin_record`. **Check the count, not just the colour.** `0 failed` is also what a module that never collected reports, and this suite's entire value is that it runs; if you see fewer than 21, or any skip, find out why before moving on rather than reading green as done.

A failure here is a **finding about the reader**, not a number to adjust. Report it with the two readers' values side by side before changing any assertion.

- [ ] **Step 4: Run the whole Python suite**

```bash
.venv/bin/python -m pytest tests/python -q
```

Expected: **`135 passed`** — the 114 baseline plus this task's 21, with no skips.

- [ ] **Step 5: Commit**

```bash
git add tests/python/test_gemmi_control.py pyproject.toml
git commit -m "test: validate map reading against gemmi node for node"
```

---

## Task 7: Audit, pin regeneration, changelog, version bump

**Risk tier:** high — durable-record writer. It regenerates `tests/cpp/pin_values.h`, the golden file every characterization test trusts as ground truth, and it runs `vrzn bump minor -y`. No library code changes, but a wrong value written here is a wrong value the whole suite then agrees with.

**Files:**
- Modify: `tests/cpp/pin_values.h` (regenerated)
- Modify: `CHANGELOG.md`
- Modify: whatever `vrzn bump minor -y` touches

**Interfaces:**
- Consumes: a **red** C++ suite and a **green** Python one. This is the only task that inherits failing tests, and the split is not incidental — it is the phase's design. `ctest` fails on exactly the union of the `PIN-RED (Task 3)` and `PIN-RED (Task 4)` blocks recorded in those two tasks' reports: Task 3's are the characterization pins that read through `interpolate_density` (`QSCORE_*`, `EDIAM_*`, `COVERAGE_*`, `FC_*`), moved by attribution 3 when the trilinear kernel became maptitude's own; Task 4's are the metric pins moved by attributions 2, 4, 5 and 6. Both tasks leave `tests/cpp/pin_values.h` untouched deliberately, because Step 5 here is the one place it is regenerated. `pytest tests/python` is green from Task 5 Step 9 onward and stays green through Task 6, so a red Python test is a defect rather than a pending repin (Step 4).
- Produces: nothing later tasks consume; this is the last task.

**Task 7 is an audit, not a migration.** It lands a commit only where it leaves an artifact behind — the regenerated pins, the CHANGELOG, the version bump. If the audit finds an unmarked `OEScalarGrid` under `tests/cpp`, that line goes back to the task that wrote it, not into a Task 7 fix commit.

- [ ] **Step 1: Run the marker audit**

```bash
git grep -n OEScalarGrid -- 'tests/cpp/*' | /usr/bin/grep -v 'OE-SCALARGRID-OK'
```

Must print nothing. For any line it does print, route it:
- If the line is one of the 154 that existed at HEAD, the per-task split names its owner: Task 3 owns `fixtures.h`, `test_fixtures.cpp`, `grid_summary.h`, `test_grid_ops.cpp`, `test_grid_ops_characterization.cpp`, `test_grid_io.cpp` and `test_input_validation.cpp:850,867,870`; Task 4 owns `generate_pins.cpp`, `test_metric_characterization.cpp`, `test_metric_analytic.cpp`, `test_density_calculator_characterization.cpp` and the other 13 lines of `test_input_validation.cpp`.
- Otherwise it is new. Find who wrote it with `git log -S '<the line text>' --oneline -- <file>` and route it there. Four tasks write C++ test source under `tests/cpp` and can leave one: Task 1 (the rejection suite in `test_input_validation.cpp`), Task 2 (`test_interpolation.cpp` and the guard in `test_grid_ops.cpp`), Task 3 and Task 4. Task 5's surface is `swig/` and `*.py`; Task 6's control is a Python test.

- [ ] **Step 2: List the marked survivors for review**

```bash
git grep -n 'OE-SCALARGRID-OK' -- 'tests/cpp/*'
```

The filter proves a marker is present, not that its reason is sound, and it bounds nothing. Put every marked line and its stated reason in the task report.

Three deliberate *constructions* are expected — §3.4's guard fixture, §5.3's reproduction test, Task 2's timing harness — and because the marker is per-line, they account for five lines, all of them in `tests/cpp/test_grid_ops.cpp`:

| Line | Owner |
|---|---|
| `OESystem::OEScalarGrid MakeGuardScalarGrid() {` | Task 2 Step 8, §3.4's guard fixture |
| `OESystem::OEScalarGrid grid(minmax, 1.0);` inside it | Task 2 Step 8, same fixture |
| `const OESystem::OEScalarGrid scalar = MakeGuardScalarGrid();` in `InterpolationEquivalence.MatchesTheValuesOpenEyePinnedInTaskTwo` | Task 2 Step 8, reduced by Task 3 Step 11 |
| `const OESystem::OEScalarGrid reference(minmax, c.spacing);` in `WrapAndPadGrid.ReproducesTheExtentsBoxConstructor` | Task 3 Step 10, §5.3's reproduction |
| `OESystem::OEScalarGrid scalar;` in `InterpolationTiming.DISABLED_OpenEyeVersusMaptitudeOn1d26` | Task 2 Step 7, the timing harness |

Two things the table does not say. Task 2 also writes a marked `scalar` local into each of its three `InterpolationFarFace.DivergesFromOpenEye*` tests, and Task 2 Step 9's `DISABLED_PrintGuardSamples` writes a sixth; all four are gone by now — Step 9 deletes the printer, Task 3 Step 11 deletes the other three with the OpenEye arm they exist for — so seeing any of them here means a deletion was skipped. And more than five is permitted: this table is what the plan foresees, not a closed set. Each extra needs a reason that survives reading, and each goes in the report.

- [ ] **Step 3: Run the remaining exit greps**

```bash
git grep -n "GetSpacing()" -- src/ include/          # exit criterion 7: must be empty
git grep -n "AsRegularGrid" -- src/ include/ swig/   # exit criterion 8: must be empty
git grep -n OEScalarGrid -- src/ include/ swig/      # exit criterion 9: must be empty
```

All three must print nothing.

- [ ] **Step 3b: Sweep the surfaces Steps 1-3 do not reach**

Steps 1-3 bound `tests/cpp`, `src/`, `include/` and `swig/`. Task 5 also migrates the Python package, the tests, the benchmarks, a data-generation script and the README, and **nothing so far greps any of them.** Four sweeps close that gap.

*Literal sweep — Python, benchmarks, generator script, README.* At HEAD this is 31 occurrences on 31 lines across eleven files; after Task 5 it must be empty:

```bash
git grep -n OEScalarGrid -- '*.py' README.md
```

`python/maptitude/maptitude.py` is in that set on purpose. It is generated, so a hit there means the `.i` still declares the old type and the `.i` is what to fix — never the proxy. `CHANGELOG.md` is deliberately **not** in the set: Task 7 Step 8 writes the token into it by design, and a sweep that forbade it would fight its own plan.

**Empty means empty; there is no permitted survivor.** The README's one hit at HEAD is `README.md:49`, `obs_grid = oegrid.OEScalarGrid()` — a live code sample, not prose about history — and Task 5 Step 11 rewrites it. Nothing in this plan adds a historical `OEScalarGrid` mention to the README; the phase's history goes in the CHANGELOG, which this sweep excludes. A survivor here is therefore a finding to report and fix, not an exemption to invoke.

*Alias sweep — C++.* Exit criterion 9 greps one literal token, so a `using` alias or a macro would satisfy it while leaving the old carrier in the signature. There are none at HEAD; this confirms the phase did not introduce one as a shortcut:

```bash
git grep -n "using .*OEScalarGrid\|typedef .*OEScalarGrid\|define .*OEScalarGrid" -- src/ include/ swig/ tests/
```

Must print nothing. The plan authorises no alias anywhere: the compatibility budget is "no shims, no dual code paths", and a type alias is exactly the shim that budget rules out.

*Residual carrier-API sweep.* Step 3's greps stop at the C++ trees — `GetSpacing()` over `src/ include/`, `AsRegularGrid` over `src/ include/ swig/` — because `tests/cpp` legitimately keeps some. The Python surface keeps none: Task 5 Step 8 converts all six `GetSpacing()` reads (on five lines; `tests/python/test_grid_wrapper.py:51` carries two), and `AsRegularGrid` has no Python hit at HEAD, so this sweep confirms the phase did not add one.

```bash
git grep -n "GetSpacing()\|AsRegularGrid" -- '*.py' README.md
```

Must print nothing.

*Unsupported carrier-API sweep — the surfaces pytest never runs.* The three sweeps above chase the carrier's *name*. This one chases the methods `OESkewGrid` does not have, and it exists because the argument that made the other Python checks cheap does not cover the whole surface. Task 5's preamble measured it: every one of these absences raises at the call, so pytest catches a missed site — but `pyproject.toml:54` sets `testpaths = ["tests/python"]`, so pytest never executes `benchmarks/`, never executes `tests/data/make_test_map.py`, and cannot execute `README.md`. Of the **40 lines** in the unsupported set at HEAD, **11 sit on those surfaces**: `benchmarks/helpers.py` (9 — `:94-96`, `:203-205`, `:224`, `:241`, `:242`), `benchmarks/bench_fc_density.py:23`, and `tests/data/make_test_map.py:34`. A stale call on any of them survives a green suite until somebody runs a benchmark.

```bash
git grep -n "\.GetValue(\|\.SetValue(\|\.SetAll(\|\.CheckValues(\|\.IsInGrid(\|\.GridIdxToElement(\|\.GridIdxToSpatialCoord(\|\.SpatialCoordToElement(\|\.SpatialCoordToGridIdx(\|\.GetXIdx(\|\.GetYIdx(\|\.GetZIdx(\|\.GetXInc(\|\.GetYInc(\|\.GetZInc(\|\.GetXMin(\|\.GetYMin(\|\.GetZMin(\|\.GetXMax(\|\.GetYMax(\|\.GetZMax(\|\.SetXDim(\|\.SetYDim(\|\.SetZDim(\|\.SetXMid(\|\.SetYMid(\|\.SetZMid(\|\.IsXMidSet(\|\.IsYMidSet(\|\.IsZMidSet(\|OEFloatGridLinearInterpolate" -- '*.py' README.md
```

Must print nothing. Two things about this one:

- **It is expected-empty, with no permitted survivor.** All 40 hits at HEAD reach the carrier: 38 are method calls on a grid object, and the other two are `oechem.OEFloatGridLinearInterpolate(grid, …)` — `tests/python/test_validation.py:225` and `benchmarks/helpers.py:242` — a free function that takes one. There is no false positive in the set to carve an exemption for. Re-verify the count of 40 before Task 5 starts if you want the before-and-after; the sweep itself only cares that the after is zero.
- **It cannot see the subscripts.** `grid[i]` and `grid[i] = v` have no greppable token, and `OESkewGrid` is not subscriptable. The two sites are `tests/python/test_maptitude.py:198-199`, both under `tests/python`, so pytest does cover exactly the part this grep cannot — the two blind spots do not overlap. Confirm those two lines by reading them, and say so in the report; do not report the grep alone as covering them.

Put all four results in the task report even when empty; "I ran it and it was empty" is the evidence, and an unreported grep is indistinguishable from one nobody ran.

- [ ] **Step 4: Reconcile the red set against the `PIN-RED` blocks before regenerating pins**

Regenerating pins against a red suite bakes whatever is broken into the golden file, permanently and invisibly. The suite is *expected* to be red here — Tasks 3 and 4 moved GridOps and metric pins that only this step's regeneration can settle — so "green before you regenerate" is not the gate. **Set equality against the two recorded red sets is.**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug 2>&1 | /usr/bin/sed -n '/The following tests FAILED:/,$p'
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
.venv/bin/python -m pytest tests/python -q
touch swig/maptitude.i && cmake --build build-debug -j
```

Build the expected set: the union of the `PIN-RED (Task 3)` block from Task 3 Step 12's report and the `PIN-RED (Task 4)` block from Task 4 Step 11's report. Tasks 5 and 6 change nothing the C++ suite links against — Task 5's surface is `swig/` and `*.py`, Task 6 adds a Python test and a dependency — so the union carries across them unchanged; a C++ test that changed colour during either is itself the finding. Compare the union to the block `ctest` just printed, as sets of test names, and write both lists plus the comparison into the task report.

Three outcomes, and only one of them lets you continue:

- **Equal** — proceed to Step 5.
- **A red name that is not in the union** — something this phase broke and nobody accounted for. Regenerating would enshrine it as the expected value. Diagnose and fix it in this task; do not add it to the union to make the sets match.
- **A union name that is now green** — a pin that was supposed to move did not, which means either the correction was reverted somewhere between Task 3 and here, or the earlier task mis-attributed a failure it should have fixed. Find out which before regenerating; a silently-restored pin is a lost correction.

The Python suite has no allowlist and no equivalent of `PIN-RED`: `pytest tests/python` must be **green outright**. A red Python test here is a defect in Task 5 or Task 6, not a pin waiting on regeneration.

- [ ] **Step 5: Regenerate the pins**

```bash
cmake --build build-debug -j --target maptitude_pin_generator
./build-debug/tests/cpp/maptitude_pin_generator > tests/cpp/pin_values.h
git diff --stat tests/cpp/pin_values.h
```

Then rebuild and re-run:

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
ctest --test-dir build-debug -N | /usr/bin/tail -1
```

Expected: **`0 tests failed`** — every name in Step 4's red set is now green, and nothing that was green went red. The total is whatever the last task to change it recorded (Global Constraints, "239 is the HEAD baseline, not a target"); check it against that number and record it, but never against 239.

- [ ] **Step 6: Attribute every moved pin**

`git diff tests/cpp/pin_values.h` and, for each changed value, name which correction moved it — by number, against **the attribution set in Global Constraints**. Do not restate the list here; cite it, the same way Tasks 3 and 4 do, so there is exactly one copy of it in this plan.

A pin that moved and matches none of the nine is a defect. Report it and stop; do not accept it into the golden file. A Tier 1 analytic test whose value moved is likewise a defect, never a repin.

**Only six of the nine are available to you here.** Items 7, 8 and 9 all live inside `wrap_and_pad_grid` and `interpolate_density_periodic`, and no pin-producing path reaches either — `tests/cpp/generate_pins.cpp` names neither function nor anything that calls one — so no pin in this file can have moved for one of those reasons. Citing 7, 8 or 9 for a moved pin is the failure mode this step exists to catch, not a way past it: it means the real cause is still unidentified. Report and stop.

- [ ] **Step 7: Commit the pins alone**

```bash
git add tests/cpp/pin_values.h
git commit -m "test: regenerate metric pins for the skew carrier"
```

Pins go in their own commit so `git show` on it is a readable record of exactly what the phase moved.

- [ ] **Step 8: Write the CHANGELOG entry**

Add a new version section to `CHANGELOG.md` above `## [0.3.0]`, in the Keep a Changelog 1.1.0 style the file already uses.

This entry is the phase's only downstream-facing artifact, and spec exit criterion 12 (spec `:1867-1883`) enumerates what it owes a reader who has code to fix. Work the list below top to bottom; **the Python-break group is the half most easily under-written, because most of it is methods that no longer exist rather than behaviour that changed.**

*The carrier and its API.*

- **Changed:** `OESkewGrid` replaces `OEScalarGrid` as the carrier everywhere — C++ signatures, SWIG typemaps, Python API. No shim, no dual path, no deprecation window.
- **Changed:** `GridParams` carries per-axis `x_spacing`, `y_spacing`, `z_spacing`; the scalar `spacing` field is gone.
- **Added:** `get_unit_cell`, `grid_node_origin`, `grid_bounds`, `grid_fractional_index`, `grid_contains`, `same_grid_geometry`, `interpolate_density_at`. `get_unit_cell`, `grid_contains` and `same_grid_geometry` are also reachable from Python; the three out-parameter helpers are C++ only.
- **Removed:** `OEGridSameGeometry` as the geometry comparison. `same_grid_geometry` raises for a grid whose geometry cannot be derived where the old check returned `false`.
- **Changed:** `vector_to_grid` raises on a size mismatch instead of silently copying the shorter of the two.

*The Python break table.* Spec §2.7 measured it as `set(dir(OEScalarGrid)) - set(dir(OESkewGrid))` on 2026.1.0. Record all five classes by name — a downstream reader needs to know which of their calls stopped existing, and "the Python API changed" does not tell them:

- **Removed (value access):** `__getitem__`, `__setitem__`, `__iter__`, `GetValue`, `SetValue`, `SetAll`, `CheckValues`. **Give the replacement path explicitly**: read through `GetValues()`, write through `SetValues(OEFloatArray, int)`, both against the x-fastest linearization `el = iz * n_x * n_y + iy * n_x + ix`. Subscripting a grid is the most common downstream idiom this phase breaks; it deserves a code sample, not a mention.
- **Removed (containment):** `IsInGrid`. `grid_contains` replaces it and is not the same predicate — see the domain change below.
- **Removed (index/coordinate maps):** `GridIdxToElement`, `GridIdxToSpatialCoord`, `SpatialCoordToElement`, `SpatialCoordToGridIdx`, `GetXIdx`, `GetXInc`, and the `GetX`/`GetY`/`GetZ` accessors.
- **Removed (box geometry):** the `GetXMin`/`GetXMax` family, `SetXDim`, `SetXMid`, `IsXMidSet`.
- **Removed (construction):** the extents-box constructor `OEScalarGrid(OEDoubleArray, spacing)`, and with it the seven-argument `OEScalarGrid(nx, ny, nz, mx, my, mz, spacing)` form. The `SetDim`/`SetUnitCell`/`SetMid` recipe under **"Constructing a grid in Python"** in Task 5 replaces both; put the recipe in the entry, with the dims/mid derivation for callers who were passing an extents box.
- **Changed (writing):** a constructed `OESkewGrid` needs `SetSpaceGroup` and a doubled unit cell before `OEWriteGrid`, or the file it writes has its origin one node off — `OEWriteGrid` returns `True` either way. Downstream code that builds a grid and writes it is affected; code that reads, scores and discards is not. Take the two lines and the reason from Task 5 Step 8a. This is an OpenEye write-path behavior the carrier switch exposes, not a maptitude API change, so say that plainly rather than filing it under maptitude's own breaks.
- **Changed (the break that is not a vanished method):** `GetSpacing()` still exists on `OESkewGrid` and still returns one scalar, where there are now three spacings. It is right on an isotropic map and **wrong and silent** on an anisotropic one. This is the only item in this group that fails without an error, so call it out as such: downstream code reading a spacing off a grid bound for maptitude must derive three, via `get_grid_params(grid).x_spacing` and siblings.
- **Removed:** the implicit `OEScalarGrid` argument conversion. Passing an `OEScalarGrid` to a maptitude function now raises `TypeError` at the boundary instead of being converted.

*The nine corrections.* Name each one, and attribute every moved value to one of them. Cite **the attribution set in Global Constraints** by number — do not restate it and do not invent a tenth. All nine appear here; these bullets are the CHANGELOG's rendering of them, not a second list. Note which kind of record each one moved: items 1 through 6 moved pins, and Step 6 has their numbers; items 7, 8 and 9 moved no pin at all — the pin generator reaches neither of the two functions they live in — so what they moved is `tests/cpp/test_grid_ops.cpp` assertions and, for item 8, the Python padded grids Task 5 Step 8 measured. Write those three from those records, not from the pin diff, which will not mention them:

- **Changed:** interpolation is maptitude's own trilinear kernel, and the node span is closed on the far face — `interpolate_density` returns data at `f == n - 1` where OpenEye returned the caller's default (attribution 3). Name which metrics moved and by how much, from Task 4's probe and Step 6's attribution.
- **Changed:** the in-grid domain narrowed. `grid_contains` is a true fractional-index test where bounding-box `IsInGrid` was not, so the outer half-spacing shell is now outside the grid and the six `src/Metric.cpp` prechecks reject points they used to accept (attribution 2).
- **Changed:** the Q-score radial step is taken from the smallest of the three node intervals rather than from one scalar spacing (attribution 4).
- **Changed:** the calculated-density FFT samples the cell at the map's per-axis intervals (attribution 5), and its origin is the first node rather than the bounding-box edge (attribution 6).
- **Changed:** both periodic wraps anchor at the node origin rather than the bounding-box edge — a half-spacing shift in where the periodic image lands (attribution 8). Two functions, so name both: `interpolate_density_periodic`, and the padded rebuild inside `wrap_and_pad_grid`. The second is the one with a visible consequence for callers — the box-edge anchor pushed part of the padded grid outside the source and filled it with the default, so a padded grid now carries real density where it carried zeros. Give the measured scale from Task 3 Step 9 sub-step (e): on the three committed validation structures, `1 932 of 32 928` values, `525 of 18 375`, and `0 of 66 096`, every one of them a zero becoming data.
- **Changed:** `wrap_and_pad_grid` tests padding against the node bounds rather than the half-spacing box, so both edges move up half a spacing (attribution 7). **Name every case whose `needs_pad` decision flipped, with its before and after** — a higher `grid_xmax` flips true to false, a higher `grid_xmin` flips false to true, and both directions are possible. Take the list verbatim from Task 3 Step 12's record; do not summarise it as a count, and do not assert that both directions occurred, or that any did, beyond what that record shows.
- **Fixed:** `wrap_and_pad_grid` centred the molecule half a spacing off on every axis (attribution 9).
- **Changed (the carrier switch itself, attribution 1):** on an anisotropic map the scalar path applied one spacing to all three axes, resampling values onto a lattice the experiment never produced. Scores on such maps move; scores on an isotropic map do not.

*The measurement.*

- **Performance:** the measured before/after from Task 2 Step 7, with the point count and repeat count. **No performance claim without that measurement behind it.**

Before committing, read the entry back against spec `:1867-1883` and confirm each clause there has a home. Exit criterion 12 is "covers every item in this step", so an item dropped here is dropped from the criterion too — which is exactly why the list above is explicit rather than a pointer.

- [ ] **Step 9: Bump the version**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn bump minor -y
git status --short
```

Do not hand-edit any version string. Commit what `vrzn` changed together with the CHANGELOG:

```bash
git add CHANGELOG.md
git add <the files vrzn changed, as reported by git status>
git commit -m "docs: record the skew-grid carrier migration and bump to 0.4.0"
```

- [ ] **Step 10: Final verification**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
.venv/bin/python -m pytest tests/python -q
touch swig/maptitude.i && cmake --build build-debug -j
/usr/bin/sed -n '2p' python/maptitude/maptitude.py
DYLD_INSERT_LIBRARIES=/usr/lib/libgmalloc.dylib \
  .venv/bin/python -m pytest tests/python/test_grid_wrapper.py -q
git status --short
```

Expected: ctest **`0 tests failed`** at the total Step 5 recorded; pytest **`135 passed`** with no skips (114 plus Task 6's 21); `# Version 4.5.0`; Guard Malloc clean; a clean working tree apart from the uncommitted plan and spec under `docs/hyperpowers/`.

---

## Exit Criteria

The phase is done when all sixteen hold. Task 7 verifies them; every task should know which ones its own work is on the hook for.

1. `ctest --test-dir build-debug` reports **`0 tests failed`**, at a total no lower than the HEAD baseline of 239. The total is expected to rise — this phase adds tests — so the criterion is the failure count, not the total; Task 7 Step 5 records the number it saw.
2. `pytest tests/python` is green at **135 passed, 0 skipped** — the HEAD baseline of 114 plus Task 6's 21. Task 6 is the only task that adds Python cases, so the total is exact, not a floor. Task 5 rewrites existing tests without adding or removing any.
3. Every Tier 1 analytic test passes **without repinning**.
4. Every metric for which Task 4 Step 1's probe reported `precheck.outer == 0` **and** `interp.face == 0` is bit-unchanged on `test_map.ccp4`. Those are the only two buckets that move; a metric with `beyond`, `interior` or `precheck.face` counts and neither moving bucket still qualifies.
5. The interpolation equivalence guard passes over its declared domain — points whose fractional index satisfies `floor(f_i) + 1 < n_i` on **all three** axes, which is the interior where both implementations interpolate from the same eight nodes — and all three far-face geometries (corner, face-bilinear, edge-linear) have their own named test outside it. Task 2 Step 8 writes both halves of all four against the live OpenEye call: the guard's `GUARD_SAMPLES` literals on the interior, and, on each far-face geometry, OpenEye's `default_value` beside maptitude's clamped blend. Task 3 Step 11 then reduces all four to their retained maptitude-only form, because the OpenEye call is gone by then and no later task can pin the departure.
6. The gemmi control **runs** and passes on all four real assets: `pytest tests/python/test_gemmi_control.py` reports **`21 passed`** — five parametrized tests over the four assets plus the single-asset `ORIGIN` test — with **`0 skipped`**. State the count, because a zero-failure count is also what an uncollected module reports; Step 2's plain `import gemmi` is what makes a missing reader an error rather than a silent pass, and this criterion is what would catch it if someone reinstated the skip.
7. `git grep "GetSpacing()" -- src/ include/` prints nothing.
8. `git grep "AsRegularGrid" -- src/ include/ swig/` prints nothing.
9. No `OEScalarGrid` appears in a public signature, and the `OEScalarGrid` SWIG machinery is deleted.
10. `wrap_and_pad_grid`'s padding decision is derived from the node bounds `[origin_i, origin_i + (n_i - 1) * spacing_i]` rather than the half-spacing box, which moves **both** edges up half a spacing. All three of the following hold:
    - Both flip directions are accounted for. A higher `grid_xmax` makes `max_x + padding > grid_xmax` less likely, so the high edge can flip `needs_pad` true to false; a higher `grid_xmin` makes `min_x - padding < grid_xmin` more likely, so the low edge can flip it false to true (`src/GridOps.cpp:178-191`). Check the record against both mechanisms rather than assuming either fired: whichever directions Task 3 Step 12 actually observed — including neither — a bare count is not an accounting.
    - **Every flipped case is named in the CHANGELOG with its before and after** — test name, direction, and the two boolean values, taken verbatim from Task 3 Step 12's record.
    - The grid a still-padding case produces **reproduces `OEScalarGrid(minmax, sp)` exactly — equal dims, equal midpoints, equal node-0 positions** — on all three §5.3 probe cases, **the non-integral-extent case included**. Node 0 is *not* at the requested low corner: §5.3 measured a requested corner of 0.0 at spacing 1.0 landing node 0 at 0.25, because the constructor centres the node lattice on the requested box centre and splits the truncation slack across both ends. Reproducing the constructor is the criterion; matching the low corner is not.
11. The Guard Malloc round trip is clean:
    ```bash
    DYLD_INSERT_LIBRARIES=/usr/lib/libgmalloc.dylib \
      .venv/bin/python -m pytest tests/python/test_grid_wrapper.py -q
    ```
12. The CHANGELOG covers every item in Task 7 Step 8, with the measurement behind the performance claim.
13. `git grep -n OEScalarGrid -- 'tests/cpp/*' | /usr/bin/grep -v 'OE-SCALARGRID-OK'` prints nothing, and every marked survivor's reason is in Task 7's report.
14. Every reachable branch of the five-check derivation contract has a test; every unreachable one is **declared** in the test file, not quietly dropped.
15. `vrzn bump minor -y` has run and its changes are committed.
16. Task 7 Step 3b's four sweeps print nothing, with no permitted survivor in any of them, and their results are in the task report: `git grep -n OEScalarGrid -- '*.py' README.md` (31 lines at HEAD, none after Task 5); the alias grep over `src/ include/ swig/ tests/`; `git grep -n "GetSpacing()\|AsRegularGrid" -- '*.py' README.md`; and the unsupported carrier-API sweep over `'*.py' README.md` (40 lines at HEAD, none after Task 5), whose report also records that `tests/python/test_maptitude.py:198-199` — the two subscripts no grep can reach — were read and migrated. `CHANGELOG.md` is out of scope for all four — Step 8 writes `OEScalarGrid` into it deliberately.
