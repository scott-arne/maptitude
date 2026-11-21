# Windows Preset Builds Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Spec:** none. The requirements come from the Windows investigation summarized under Background, and the owner chose all four fixes on 2026-10-16.

**Goal:** Windows builds from the shipped CMake presets configure, link, and pass the C++ suite, including `tests/cpp/test_map_io.cpp`, and a Windows CI job keeps them that way.

**Architecture:** CMake changes make the presets name their configuration, make MSVC use the release C runtime in every configuration, and keep the openeye-toolkits lookup off Windows. The map I/O test file gets platform-neutral spellings for its three POSIX dependencies. A new job in `cpp-tests.yml` builds and tests both presets on `windows-latest`, and Windows-only failures it surfaces are triaged one at a time.

**Tech Stack:** CMake 3.21+ presets (schema version 3 after Task 1; 6 today), MSVC via the Visual Studio generator, GoogleTest v1.15.2, GitHub Actions.

## Background

Three CI rounds on the throwaway branch `ci/windows-preset-check` (runs 38984000256, 38985911466, 38987865288; windows-latest, Visual Studio 18 2026, SDK 2026.1.0, SWIG 4.5.1, Python 3.11) established:

- The presets name no generator, so Windows gets Visual Studio, a multi-config generator. It ignores `CMAKE_BUILD_TYPE`, and the build presets name no `configuration`, so `cmake --build --preset release` builds Debug.
- A Debug build compiles with `/MDd` and `_DEBUG`. OpenEye's Windows SDK (`OpenEye-toolkits-2026.1.0-win-x64-MD.zip`) ships static libraries built `MD_DynamicRelease`, so the link fails with LNK2038, and under `_DEBUG` Python's `pyconfig.h` requests `python311_d.lib`, which the python.org installer does not ship (LNK1104). This fails identically with `OPENEYE_USE_SHARED` ON or OFF.
- Either `cmake --build --preset release --config Release` or configuring Debug with `-DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreadedDLL` links `_maptitude.pyd`. With either, 192 of 192 Python tests pass, the extension imports only `python3.dll` among Python DLLs, and all 303 C++ cases outside `test_map_io.cpp` pass.
- `CMakeLists.txt:70-72` runs `find_package(OpenEyePython REQUIRED)` when `OPENEYE_USE_SHARED` is ON. The preset sets it ON (PR #1), and cmake-openeye forces it OFF on Windows only later, inside `find_package(OpenEye)` (cmake-openeye v1.2.1 `FindOpenEye.cmake:80-87`). So a Windows preset configure fails without openeye-toolkits installed. Confirmed by a pair of jobs: as shipped it fails; with `-DOPENEYE_USE_SHARED=OFF` it configures.
- `tests/cpp/test_map_io.cpp:33` includes `<unistd.h>`, which MSVC lacks (C1083). The file also calls `::getpid()` at 12 sites, compares `::stat` mode bits in one case, and creates symlinks in another. Its 69 cases have never run on Windows.
- nanoflann (fetched at `CMakeLists.txt:27-32`) builds its examples and unit tests and registers `unit_tests_build` and `unit_tests_run` with this project's ctest. `unit_tests_build` runs `cmake --build` with no configuration, so under Visual Studio it builds Debug, and a Release ctest run reports `unit_tests_run` as Not Run, which counts as a failure.

## Global Constraints

- Work on branch `fix/windows-preset-builds` from master `14cd5b5` (0.6.2). Do not push; the controller pushes and opens the PR.
- Never include a `Co-Authored-By` line or any AI attribution in commits.
- Before each commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- Each fix commit adds its CHANGELOG entry under `## [Unreleased]` at the top of `CHANGELOG.md` (create the heading in the first task that needs it). The release commit later renames that heading.
- The Linux C++ jobs, the wheel workflow, and wheel contents must not change behavior. The wheel build uses Release, where the MSVC default runtime is already `MultiThreadedDLL`.
- Do not hand-edit version strings.
- C++ naming: classes and methods `PascalCase`, free functions `PascalCase` in this test file's existing helpers (`AssetPath`, `CountTemporarySiblings`), variables `lower_snake_case`.
- Comments explain why, in complete sentences, at the density of the surrounding code.
- Scratch build directories go under `$TMPDIR`, are left in place at the end of the task, and are reported to the controller. The Bash sandbox refuses to delete the `.git` directories FetchContent creates inside them.
- Local machine paths for macOS verification: `OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal`, Python `/Users/johnss51/Development/cpp/maptitude/.venv/bin/python` (absolute paths, so they also work from a worktree, which has no `.venv` or `CMakeUserPresets.json`).

## Grounding

- Platform guard for the pid: `src/MapIO.cpp:30-41` (include guard and its comment) and `src/MapIO.cpp:384-396` (`ProcessId()` and its doc comment), the exact spelling the test helper must mirror.
- Cache default that a user can override: none in this repo for a non-FORCE cache default. `CMakeLists.txt:20-23` shows the repo's only `CACHE ... FORCE` sets, which this plan does not imitate (the runtime default must stay overridable).
- CMake comment style: `CMakeLists.txt:48-67` (SWIG floor) and `CMakeLists.txt:102-114` (PocketFFT).
- Presets file shape: `CMakePresets.json` (whole file, 4-space JSON indent; declares schema version 6 today, which Task 1 lowers to 3).
- Workflow job shape for a GCS-downloaded Windows SDK: `.github/workflows/build-wheels.yml:394-475` (Windows job: setup-python, msvc-dev-cmd, GCP auth, zip download, README version assertion, license).
- Workflow job shape for ctest: `.github/workflows/cpp-tests.yml:15-155` (Linux job), including the `--no-tests=error` rationale at lines 150-154.
- Test helper style: `tests/cpp/test_map_io.cpp:316-355` (`CountTemporarySiblings`, doc comment explaining why), `tests/cpp/test_map_io.cpp:1469-1474` (`CandidateBeside`).
- Test skip with reason: none in `tests/cpp` uses `GTEST_SKIP` today. Use `GTEST_SKIP() << "<reason>";`, the GoogleTest v1.15.2 form.
- CHANGELOG entry shape: `CHANGELOG.md` `## [0.6.2]` section (prose bullets that give the reason with the change).
- README build section: `README.md:38-49`.

---

### Task 1: CMake and preset fixes

**Risk tier:** standard — multi-file build configuration whose Windows effect is verified only by Task 3's CI job.

**Files:**
- Modify: `CMakeLists.txt` (after line 12; before line 42; lines 70-72)
- Modify: `CMakePresets.json` (`version`, `buildPresets`, new `testPresets`)
- Modify: `README.md` (after line 48)
- Modify: `CHANGELOG.md` (new `## [Unreleased]` above `## [0.6.2]`)

**Interfaces:**
- Produces: cache entry `CMAKE_MSVC_RUNTIME_LIBRARY:STRING=MultiThreadedDLL` on MSVC; build presets `debug`/`release` with `configuration` `Debug`/`Release`; test presets `debug`/`release`. Task 3's workflow asserts the cache entry and runs `cmake --build --preset <p>` and `ctest --preset <p>`.

**Mirror:** `CMakeLists.txt:48-67` for comment style.

- [ ] **Step 1: Record the baseline test listing**

Run from the repo root (or worktree root):

```bash
OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal \
  cmake --preset debug -B "$TMPDIR/maptitude-task1-before" \
  -DPython3_EXECUTABLE=/Users/johnss51/Development/cpp/maptitude/.venv/bin/python
ctest --test-dir "$TMPDIR/maptitude-task1-before" -N | grep -E 'unit_tests_(build|run)'
ls -d "$TMPDIR/maptitude-task1-before/_deps/nanoflann-build/examples" "$TMPDIR/maptitude-task1-before/_deps/nanoflann-build/tests"
```

Expected: `unit_tests_build` and `unit_tests_run` are listed (nanoflann's, registered at configure time), and both nanoflann build subdirectories exist. This is the state Step 2 changes. The tree is not built, so `ctest -N` does not yet list the GoogleTest cases, which are discovered at build time; Step 5 pins the built count.

- [ ] **Step 2: Add the MSVC runtime default and drop nanoflann's tests and examples**

In `CMakeLists.txt`, after `set(CMAKE_EXPORT_COMPILE_COMMANDS ON)` (line 12), insert:

```cmake

# OpenEye's Windows SDK ships static libraries built against the release C
# runtime (/MD) only, and under _DEBUG Python's pyconfig.h links
# python3XX_d.lib, which the python.org installer does not ship. A build on the
# debug runtime (/MDd), which is what a Debug configuration defaults to, can
# link neither, so every configuration uses the release runtime; Debug keeps /Od
# and its debug information. A cache default, so it can still be overridden.
if(MSVC)
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreadedDLL" CACHE STRING
        "MSVC C runtime for every configuration")
endif()
```

Then, immediately before `FetchContent_MakeAvailable(nanoflann cmake_openeye)` (line 42), insert:

```cmake
# nanoflann's examples and unit tests are not this project's to build or run.
# Its tests also register with this project's ctest, and their build step names
# no configuration, so under a multi-config generator a Release ctest run
# reports nanoflann's unit_tests_run as Not Run. nanoflann declares CMake 3.5,
# under which option() ignores a plain variable unless CMP0077 defaults to NEW.
set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
set(NANOFLANN_BUILD_EXAMPLES OFF)
set(NANOFLANN_BUILD_TESTS OFF)
```

The policy default reaches only nanoflann: this project (3.16), cmake-openeye (3.16, whose `option(OPENEYE_USE_SHARED ...)` runs in this project's scope) and googletest v1.15.2 (3.13) already have CMP0077 NEW through their own `cmake_minimum_required`.

- [ ] **Step 3: Keep the openeye-toolkits lookup off Windows**

Replace `CMakeLists.txt:70-72`:

```cmake
if(OPENEYE_USE_SHARED)
    find_package(OpenEyePython REQUIRED)
endif()
```

with:

```cmake
# cmake-openeye forces OPENEYE_USE_SHARED OFF on Windows, where neither the SDK
# nor the openeye-toolkits wheel ships MSVC import libraries, but it does so
# inside find_package(OpenEye) below. Checked here first, the preset's ON would
# make a Windows configure require an openeye-toolkits the build never uses.
if(OPENEYE_USE_SHARED AND NOT WIN32)
    find_package(OpenEyePython REQUIRED)
endif()
```

- [ ] **Step 4: Declare schema version 3, name the configuration in the build presets, and add test presets**

In `CMakePresets.json`, change `"version": 6` to `"version": 3`. Schema 6 needs CMake 3.25, so every `cmake --preset` fails on the 3.21–3.24 that `cmakeMinimumRequired` and the README admit. Schema 3 is CMake 3.21's, and it carries everything this file uses after this step: `hidden`, `inherits`, `binaryDir` with `${sourceDir}`, build-preset `configuration`, and test presets with `configuration`, `output.outputOnFailure`, `execution.noTestsAction` and `execution.timeout`.

Then replace the `buildPresets` array with:

```json
    "buildPresets": [
        {
            "name": "debug",
            "configurePreset": "debug",
            "configuration": "Debug"
        },
        {
            "name": "release",
            "configurePreset": "release",
            "configuration": "Release"
        }
    ],
    "testPresets": [
        {
            "name": "debug",
            "configurePreset": "debug",
            "configuration": "Debug",
            "output": {
                "outputOnFailure": true
            },
            "execution": {
                "noTestsAction": "error",
                "timeout": 60
            }
        },
        {
            "name": "release",
            "configurePreset": "release",
            "configuration": "Release",
            "output": {
                "outputOnFailure": true
            },
            "execution": {
                "noTestsAction": "error",
                "timeout": 60
            }
        }
    ]
```

`configuration` is what a multi-config generator builds; single-config generators (Ninja, Makefiles) ignore it. `noTestsAction` and `timeout` match the Linux CI's `--no-tests=error --timeout 60`.

- [ ] **Step 5: Verify on macOS**

```bash
cmake --list-presets=all
# The documented floor. conda-forge's CMake 3.21.3 was installed for this on
# 2026-10-16; if the prefix is gone, recreate it with:
#   CONDA_PKGS_DIRS="$TMPDIR/cmake321-pkgs" /opt/homebrew/bin/micromamba create -y -q \
#     -p "$TMPDIR/cmake321-env" -c conda-forge --override-channels 'cmake=3.21'
# A copy holds only the presets file, because the owner's untracked
# CMakeUserPresets.json declares version 6 and 3.21 rejects it on its own.
mkdir -p "$TMPDIR/maptitude-task1-presets" && cp CMakePresets.json "$TMPDIR/maptitude-task1-presets/"
printf 'cmake_minimum_required(VERSION 3.16)\nproject(x NONE)\n' > "$TMPDIR/maptitude-task1-presets/CMakeLists.txt"
(cd "$TMPDIR/maptitude-task1-presets" && "$TMPDIR/cmake321-env/bin/cmake" -S . --list-presets=all)
OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal \
  cmake --preset debug -B "$TMPDIR/maptitude-task1-after" \
  -DPython3_EXECUTABLE=/Users/johnss51/Development/cpp/maptitude/.venv/bin/python
cmake --build "$TMPDIR/maptitude-task1-after" --config Debug -j
ctest --test-dir "$TMPDIR/maptitude-task1-after" -C Debug --output-on-failure -j8 --no-tests=error
echo "ctest exit: $?"
nanoflann_tests=$(ctest --test-dir "$TMPDIR/maptitude-task1-after" -N | grep -cE 'unit_tests_(build|run)' || true)
echo "nanoflann tests registered: ${nanoflann_tests}"
for sub in examples tests; do
  test -d "$TMPDIR/maptitude-task1-before/_deps/nanoflann-build/${sub}" && echo "before: ${sub} present"
  test -d "$TMPDIR/maptitude-task1-after/_deps/nanoflann-build/${sub}" && echo "after: ${sub} PRESENT (wrong)" || echo "after: ${sub} absent"
done
grep -c '^CMAKE_MSVC_RUNTIME_LIBRARY' "$TMPDIR/maptitude-task1-after/CMakeCache.txt" || true
```

Expected:
- `--list-presets=all` lists configure, build and test presets `debug` and `release` with no JSON error, under both the system CMake and CMake 3.21.3. (Before this task, 3.21.3 refuses the version-6 file with `Unrecognized "version" field`; measured 2026-10-16.)
- The build succeeds, ctest reports `100% tests passed out of 372` (373 registered including the disabled `InterpolationTiming.OpenEyeVersusMaptitudeOn1d26`; 375 before minus nanoflann's two), and `ctest exit: 0`.
- `nanoflann tests registered: 0`.
- `before: examples present`, `before: tests present`, `after: examples absent`, `after: tests absent`. This checks the effect, not the cache: with CMP0077 NEW, nanoflann's `option()` takes the plain variable and writes no cache entry, so the cache carries no `NANOFLANN_BUILD_*` line to grep for, and a stale `ON` left in a reused cache is shadowed by the plain variable.
- The last count is `0`: `CMAKE_MSVC_RUNTIME_LIBRARY` is set only under MSVC.

If the 372 figure differs, report the actual count and the reason before continuing; do not adjust the expectation to fit.

- [ ] **Step 6: Document the presets in the README**

After the patchelf paragraph, which ends at `README.md:49` (`without it the editable import fails ...`), and before `## Quick Start`, insert (the outer `~~~` fence is the plan's, not part of the text):

~~~markdown

The CMake presets configure into `build-debug` and `build-release`. Set
`OPENEYE_ROOT` in the environment, or in a `CMakeUserPresets.json`, then:

```bash
cmake --preset release
cmake --build --preset release
ctest --preset release
```

On Linux and macOS the presets link openeye-toolkits' shared libraries, so the
package must be installed in the Python CMake finds. On Windows they link the
OpenEye SDK statically and do not need it, and every configuration, Debug
included, builds against the release C runtime (`/MD`), because the OpenEye
Windows SDK ships release-runtime libraries only.
~~~

- [ ] **Step 7: Add the CHANGELOG entry**

In `CHANGELOG.md`, insert above `## [0.6.2]`:

```markdown
## [Unreleased]

### Fixed

- Windows builds from the CMake presets link. The presets name no generator,
  so Windows gets Visual Studio, which ignores `CMAKE_BUILD_TYPE` and built the
  Debug configuration even from the release preset. A Debug build could not
  link at all: OpenEye's Windows SDK ships static libraries built against the
  release C runtime only, and under `_DEBUG` Python's `pyconfig.h` asks for
  `python311_d.lib`, which the python.org installer does not ship. The build
  presets now name their configuration, and MSVC builds use the release runtime
  (`/MD`) in every configuration, overridable through
  `CMAKE_MSVC_RUNTIME_LIBRARY`.

- A preset configure on Windows no longer requires openeye-toolkits. 0.6.2's
  presets set `OPENEYE_USE_SHARED=ON`, and `CMakeLists.txt` looked for the
  package before cmake-openeye turned shared mode off for Windows, so the
  configure failed without a package the Windows build never uses.

- nanoflann's own examples and unit tests are no longer built, and its two
  tests no longer run in this project's ctest.

- `CMakePresets.json` declared schema version 6, which needs CMake 3.25, so
  every preset command failed on the CMake 3.21–3.24 that the README and the
  file's own `cmakeMinimumRequired` admit. It now declares version 3, CMake
  3.21's, which carries everything the presets use.

### Added

- `debug` and `release` test presets: `ctest --preset release`.

```

- [ ] **Step 8: Commit**

```bash
git add CMakeLists.txt CMakePresets.json README.md CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: link Windows preset builds and keep the toolkits lookup off Windows"
```

Expected: scan prints `hits: 0`.

---

### Task 2: Make test_map_io.cpp compile and hold its premises on Windows

**Risk tier:** standard — a 2273-line test file with 14 edit sites whose Windows compile is verified only by Task 3's CI job.

**Files:**
- Modify: `tests/cpp/test_map_io.cpp` (lines 32-33; the anonymous namespace opening at line 49; the 12 `::getpid()` sites at lines 102, 168, 226, 252, 339, 371, 1419, 1472, 1515, 1597, 1658, 1926; the case at 1340-1372; the symlink creation at 1535)
- Modify: `CHANGELOG.md` (`## [Unreleased]`)

**Interfaces:**
- Consumes: nothing from Task 1.
- Produces: `long TestProcessId()` in the file's first anonymous namespace.

**Mirror:** `src/MapIO.cpp:384-396` (`ProcessId()`), whose spelling `TestProcessId` must match so the leak counter's prefix matches write_map's temporary name.

- [ ] **Step 1: Record the baseline**

```bash
cmake --build /Users/johnss51/Development/cpp/maptitude/build-debug --target maptitude_tests -j
(set -o pipefail; ctest --test-dir /Users/johnss51/Development/cpp/maptitude/build-debug -R '^MapIo' -j8 | tail -3); echo "ctest exit: $?"
```

If working in a worktree, build a scratch tree instead with Task 1's Step 5 configure command (directory `$TMPDIR/maptitude-task2`) and run the same ctest against it.

Expected: `100% tests passed out of 69` and `ctest exit: 0`. This number must be unchanged after Step 6.

- [ ] **Step 2: Replace the POSIX includes**

Replace `tests/cpp/test_map_io.cpp:32-33`:

```cpp
#include <sys/stat.h>
#include <unistd.h>
```

with:

```cpp
// MSVC has no <unistd.h> and declares _getpid() in <process.h>; TestProcessId
// below is where the two spellings meet.
#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif
```

`<sys/stat.h>` goes because Step 4 removes the only `::stat` use.

- [ ] **Step 3: Use TestProcessId at all 12 sites, then add it**

Replace the call sites first. The order matters: run after the helper exists, this substitution would also rewrite the `::getpid()` inside the helper's own body into a call to itself.

```bash
sed -i '' 's/::getpid()/TestProcessId()/g' tests/cpp/test_map_io.cpp
grep -c 'TestProcessId()' tests/cpp/test_map_io.cpp
grep -n 'getpid' tests/cpp/test_map_io.cpp
```

Expected: the count is `12`, and the second grep shows only the include comment from Step 2 (`_getpid()`). The site at former line 1658 becomes `ASSERT_GT(TestProcessId(), 9)`, which is intended.

Then, immediately after `namespace {` (the first one, before `AssetPath`), insert:

```cpp
/// This process's id, spelled as src/MapIO.cpp's ProcessId spells it.
///
/// write_map names its temporary ".maptitude-<pid>-<hex><ext>", and the leak
/// counter, the decoys and the candidate names below rebuild that prefix to
/// find it, so they must read the pid the same way the library does. MSVC
/// declares _getpid() in <process.h>; POSIX declares getpid() in <unistd.h>.
long TestProcessId() {
#ifdef _WIN32
    return static_cast<long>(::_getpid());
#else
    return static_cast<long>(::getpid());
#endif
}

```

```bash
grep -n 'getpid' tests/cpp/test_map_io.cpp
grep -c 'TestProcessId()' tests/cpp/test_map_io.cpp
```

Expected: the first grep shows the include comment and the helper's doc comment and body (`_getpid()`, `::_getpid()`, `::getpid()`) and nothing else; the count is `13` (12 call sites plus the definition).

- [ ] **Step 4: Compare modes through std::filesystem**

In `TEST(MapIoWriteTest, LeavesTheDestinationAtTheModeAnOrdinaryCreateGives)`, keep the existing comment block and append to it, after `// suite runs.`:

```cpp
    //
    // std::filesystem reports the POSIX permission bits where there are any,
    // the same twelve bits st_mode & 07777 gave. On Windows its permissions
    // reflect only the read-only attribute, so there the case checks that the
    // published map is as writable as an ordinary create.
```

Replace the two `struct ::stat` blocks and the final `EXPECT_EQ` (from `struct ::stat reference_info {};` through the end of the test body) with:

```cpp
    const auto mode_of = [](const std::string& path, std::error_code& error) {
        return static_cast<unsigned int>(
            std::filesystem::status(path, error).permissions() &
            std::filesystem::perms::mask);
    };

    std::error_code error;
    const unsigned int reference_mode = mode_of(reference.Str(), error);
    ASSERT_FALSE(error) << "cannot stat " << reference.Str() << ": "
                        << error.message();

    ScratchPath out(".ccp4");
    write_map(out.Str(), *source.grid, source.symops);
    const unsigned int written_mode = mode_of(out.Str(), error);
    ASSERT_FALSE(error) << "cannot stat " << out.Str() << ": "
                        << error.message();

    EXPECT_EQ(written_mode, reference_mode)
        << "the written map's mode is not the one an ordinary create gives in "
           "this directory under this umask";
}
```

Keep the `ScratchPath reference(".reference");` block above it unchanged.

- [ ] **Step 5: Skip the symlink case where a symlink cannot be made**

In `TEST(MapIoWriteTest, ReservationSkipsASymlinkAtTheCandidateWhateverItResolvesTo)`, replace:

```cpp
        std::filesystem::create_symlink(c.to, link);
```

with:

```cpp
        std::error_code link_error;
        std::filesystem::create_symlink(c.to, link, link_error);
#ifdef _WIN32
        // Creating a symlink on Windows takes SeCreateSymbolicLinkPrivilege,
        // which an unelevated account without Developer Mode does not hold.
        // That says nothing about the reservation, so it is a skip.
        if (link_error) {
            std::filesystem::remove(target);
            GTEST_SKIP() << "cannot create a symlink here: "
                         << link_error.message();
        }
#endif
        ASSERT_FALSE(link_error) << "cannot create " << link.string() << ": "
                                 << link_error.message();
```

- [ ] **Step 6: Build and run the map I/O cases on macOS**

```bash
cmake --build /Users/johnss51/Development/cpp/maptitude/build-debug --target maptitude_tests -j
(set -o pipefail; ctest --test-dir /Users/johnss51/Development/cpp/maptitude/build-debug -R '^MapIo' -j8 --output-on-failure | tail -3); echo "ctest exit: $?"
grep -nE '::getpid|::stat|struct ::stat|unistd' tests/cpp/test_map_io.cpp
```

(Use `$TMPDIR/maptitude-task2` instead of `build-debug` if working in a worktree.)

Expected: `100% tests passed out of 69` and `ctest exit: 0`; the grep shows only the include comment from Step 2 (`MSVC has no <unistd.h>`), the `#include <unistd.h>` under `#else`, and the `::getpid()` inside `TestProcessId`.

- [ ] **Step 7: Prove the mode case still discriminates on POSIX**

The new comparison must still fail when the two modes differ. Temporarily make the reference read-only after creating it, by inserting this line right after the `ofstream` block that writes it:

```cpp
std::filesystem::permissions(reference.Str(), std::filesystem::perms::owner_read);
```

Rebuild, run `ctest --test-dir <dir> -R 'LeavesTheDestinationAtTheModeAnOrdinaryCreateGives' --output-on-failure`, and confirm it FAILS with the "mode is not the one" message. Then remove the inserted line, rebuild, and confirm it passes. Do not commit the inserted line.

- [ ] **Step 8: Add the CHANGELOG entry**

Under `## [Unreleased]` in `CHANGELOG.md`, add to `### Fixed`:

```markdown
- `tests/cpp/test_map_io.cpp` compiles on Windows. It included `<unistd.h>`,
  which MSVC lacks, for `getpid`; the pid now comes from a helper spelled as
  the library's own, under `_getpid()` on Windows, because the leak counter has
  to rebuild the temporary's name exactly. The mode case compares
  `std::filesystem` permissions instead of `st_mode`, which on Windows checks
  that the published map is as writable as an ordinary create, and the symlink
  case skips, with the reason, where Windows withholds the privilege to make a
  symlink.
```

- [ ] **Step 9: Commit**

```bash
git add tests/cpp/test_map_io.cpp CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: make the map I/O tests compile and hold on Windows"
```

---

### Task 3: Windows C++ CI job

**Risk tier:** high — the new job is issued OIDC tokens (`id-token: write`) and pulls the licensed OpenEye SDK and license from GCS, a security surface, and it runs on `pull_request`.

**Files:**
- Modify: `.github/workflows/cpp-tests.yml` (top-level `env`; new `windows` job after the `ctest` job)
- Modify: `CHANGELOG.md` (`## [Unreleased]`)

**Interfaces:**
- Consumes: Task 1's build/test presets and `CMAKE_MSVC_RUNTIME_LIBRARY` cache entry; Task 2's Windows-compilable test file.

**Mirror:** `.github/workflows/build-wheels.yml:394-475` for the Windows SDK steps; `.github/workflows/cpp-tests.yml:15-155` for job shape and comment style.

- [ ] **Step 1: Add SWIG_VERSION to the workflow env**

In `.github/workflows/cpp-tests.yml`, after `OPENEYE_VERSION: "2026.1.0"`, add:

```yaml
  # The Windows job builds from the presets, which build the Python bindings,
  # so it needs SWIG. Same pin as build-wheels.yml.
  SWIG_VERSION: "4.5.1"
```

- [ ] **Step 2: Add the Windows job**

Append to `jobs:` after the `ctest` job:

```yaml

  # The wheel job builds through scripts/build_python.py, so nothing else
  # builds from the presets or compiles the C++ suite on Windows. This job does
  # both, the way a Windows developer would: the presets as shipped, the
  # default generator (Visual Studio, multi-config), and no openeye-toolkits,
  # which a Windows configure must not need.
  windows:
    name: windows-x64-${{ matrix.preset }}
    runs-on: windows-latest
    permissions:
      contents: read
      id-token: write  # Required for Workload Identity Federation
    strategy:
      fail-fast: false
      matrix:
        preset: [debug, release]
    defaults:
      run:
        shell: bash
    env:
      # ilammy/msvc-dev-cmd still ships with `using: node20`; see build-wheels.yml.
      FORCE_JAVASCRIPT_ACTIONS_TO_NODE24: true
    steps:
      - uses: actions/checkout@v6

      - name: Setup Python
        uses: actions/setup-python@v6
        with:
          python-version: '3.11'

      - name: Setup MSVC dev environment
        uses: ilammy/msvc-dev-cmd@v1
        with:
          arch: x64

      - name: Install SWIG
        run: python -m pip install "swig==${SWIG_VERSION}"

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
          mkdir -p "${RUNNER_TEMP}/openeye-extract"
          curl -fsSL \
            -H "Authorization: Bearer ${{ steps.gcp-auth.outputs.access_token }}" \
            "https://storage.googleapis.com/${GCS_BUCKET}/OpenEye-toolkits-${OPENEYE_VERSION}-win-x64-MD.zip" \
            -o "${RUNNER_TEMP}/sdk.zip"
          unzip -q "${RUNNER_TEMP}/sdk.zip" -d "${RUNNER_TEMP}/openeye-extract"
          rm "${RUNNER_TEMP}/sdk.zip"
          sdk_inner=$(find "${RUNNER_TEMP}/openeye-extract" -maxdepth 1 -mindepth 1 -type d | head -n1)
          README="$(find "${sdk_inner}" -maxdepth 2 -name README.txt -print -quit)"
          if [ -z "${README}" ]; then
            echo "FAIL: no README.txt in the extracted SDK; cannot confirm the version"
            exit 1
          fi
          grep -F "OpenEye Toolkits v${OPENEYE_VERSION} for " "${README}" || {
            echo "FAIL: extracted SDK is not ${OPENEYE_VERSION}"
            head -3 "${README}"
            exit 1
          }
          # The preset reads OPENEYE_ROOT from the environment. A forward-slash
          # Windows path, because CMake does not understand /d/a/... MSYS paths.
          echo "OPENEYE_ROOT=$(cygpath -m "${sdk_inner}")" >> "$GITHUB_ENV"

      - name: Download the OpenEye license
        run: |
          set -euo pipefail
          curl -fsSL \
            -H "Authorization: Bearer ${{ steps.gcp-auth.outputs.access_token }}" \
            "https://storage.googleapis.com/${GCS_BUCKET}/oe_license.txt" \
            -o "${RUNNER_TEMP}/oe_license.txt"
          echo "OE_LICENSE=${RUNNER_TEMP}/oe_license.txt" >> "$GITHUB_ENV"

      # The runner has several Pythons; pin the one setup-python installed, as
      # a CMakeUserPresets.json would.
      - name: Configure from the preset
        run: |
          PY="$(python -c 'import sys; print(sys.executable)')"
          cmake --preset ${{ matrix.preset }} -DPython3_EXECUTABLE="${PY}"

      - name: Assert the Windows link configuration
        run: |
          set -euo pipefail
          CACHE="build-${{ matrix.preset }}/CMakeCache.txt"
          grep -qx 'OPENEYE_USE_SHARED:BOOL=OFF' "${CACHE}" || {
            echo "FAIL: expected the static OpenEye SDK"
            grep '^OPENEYE_USE_SHARED' "${CACHE}" || true
            exit 1
          }
          grep -qx 'CMAKE_MSVC_RUNTIME_LIBRARY:STRING=MultiThreadedDLL' "${CACHE}" || {
            echo "FAIL: expected the release C runtime in every configuration"
            grep '^CMAKE_MSVC_RUNTIME_LIBRARY' "${CACHE}" || true
            exit 1
          }

      - name: Build from the preset
        run: cmake --build --preset ${{ matrix.preset }} --parallel

      - name: Run ctest from the preset
        run: ctest --preset ${{ matrix.preset }}
```

Validate the YAML locally:

```bash
python3 -c "import yaml,sys; d=yaml.safe_load(open('.github/workflows/cpp-tests.yml')); print(sorted(d['jobs']))"
```

Expected: `['ctest', 'windows']`. (If PyYAML is not importable from `python3`, use `/Users/johnss51/Development/cpp/maptitude/.venv/bin/python`; do not install anything.)

- [ ] **Step 3: Add the CHANGELOG entry and commit**

Under `## [Unreleased]`, add to `### Added`:

```markdown
- The C++ tests workflow builds and tests both presets on Windows. The wheel
  job builds through `scripts/build_python.py` and runs no C++ tests, so until
  now nothing built from the presets or compiled the C++ suite on Windows.
```

```bash
git add .github/workflows/cpp-tests.yml CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "ci: build and test both presets on Windows"
```

---

### Task 4: Windows CI gate (controller)

**Risk tier:** standard — pushes a feature branch and opens a PR, and writes follow-up tasks into this plan; it changes no code itself.

This task is the controller's. It is a gate: no later task starts until it has a result.

- [ ] **Step 1: Push and open the PR**

Push `fix/windows-preset-builds` and open a PR to master. The `C++ tests` workflow runs on `pull_request`.

- [ ] **Step 2: Watch the run**

`gh run watch <run-id> --exit-status`. Expected: `linux-x64-openmp`, `linux-x64-serial`, `windows-x64-debug` and `windows-x64-release` all pass. If they do, go to Task 5.

Unknown: which of the 69 map I/O cases, if any, fail at runtime on Windows. Validated by this run, before Task 5.

- [ ] **Step 3: Write one follow-up task per demonstrated failure (only if Step 2 shows any)**

For each distinct failure, classify it with hyperpowers:systematic-debugging against the run's log before writing anything:

1. **The test asserts a POSIX-only premise** (a path, permission, or locking behavior Windows does not have, and that maptitude does not promise there). The follow-up restates the assertion so it holds on both platforms when it can; otherwise it adds `GTEST_SKIP()` under `#ifdef _WIN32` with a message naming the Windows fact. It never skips a whole case to hide an assertion that would pass. Files: `tests/cpp/test_map_io.cpp`, `CHANGELOG.md`. Tier: standard.
2. **maptitude misbehaves on Windows** (a wrong result, a temporary left behind, a damaged destination). The follow-up fixes `src/` with the failing case as its regression test. Files: the `src/` file, `CHANGELOG.md`. Tier: high, because `src/MapIO.cpp` is the code that writes and replaces the user's files.
3. **The failure bears on write_map's safety guarantees** (it follows a symlink, truncates a file it did not create, publishes a partial file, or leaves the destination missing after a failed write). No follow-up is written. Stop and bring the evidence to the owner.

Each follow-up is written into this plan as `Task 4.N` with exact files, the failing case and its log excerpt, the change, its CHANGELOG `### Fixed` entry under `## [Unreleased]`, and its tier, before an implementer starts it. Each is its own commit. After each batch, the controller pushes and repeats Step 2 until all four jobs pass.

---

### Task 5: Retire the throwaway investigation branch (controller)

**Risk tier:** high — deletes a remote and a local branch.

`ci/windows-preset-check` was created by the controller on 2026-10-16 to run the investigation, holds only `.github/workflows/windows-preset-check.yml` on top of master `14cd5b5`, and nothing else references it. Run only after Task 4 ends green.

- [ ] **Step 1: Confirm what both refs hold, and record the tip**

```bash
git fetch origin
remote_tip=$(git rev-parse origin/ci/windows-preset-check)
local_tip=$(git rev-parse ci/windows-preset-check)
echo "remote ${remote_tip}  local ${local_tip}"
git log --oneline 14cd5b5.."${remote_tip}"
git diff --stat 14cd5b5 "${remote_tip}"
```

Expected: the two tips are equal (`a4a33d0...` when this plan was written), the log shows three `ci:` commits, and the diff touches only `.github/workflows/windows-preset-check.yml`. If the tips differ or anything else appears, stop and report it; nothing is deleted.

- [ ] **Step 2: Delete the local branch without force**

```bash
git branch -d ci/windows-preset-check
```

`-d` refuses unless the branch is fully merged into its upstream, which Step 1 showed it equals, so it cannot drop a commit that exists only locally. If it refuses, stop and report.

- [ ] **Step 3: Delete the remote branch, leased to the inspected tip**

```bash
git push origin --delete --force-with-lease=ci/windows-preset-check:"${remote_tip}" ci/windows-preset-check
```

The lease makes the delete fail if the remote branch moved after Step 1's fetch, so only the commits inspected there can be removed. Run Steps 1–3 in one shell so `remote_tip` carries over.

---

### Task 4.1: Refuse a dangling symlink at the temporary's name on Windows

**Risk tier:** high — changes how `write_map` creates the file it later renames over the user's destination, on one platform, in code CI alone can compile.

Written by the controller from Task 4's first CI run; the owner chose this fix on 2026-10-17 over documenting a Windows-only limitation.

**Failing case and evidence:** CI run 39010707606 (PR #2, head b11b3f6), both `windows-x64-debug` and `windows-x64-release`, 371 of 372 passing. The sole failure:

```
MapIoWriteTest.ReservationSkipsASymlinkAtTheCandidateWhateverItResolvesTo
test_map_io.cpp(1586): error: Expected equality of these values:
  reserved
    Which is: "C:\\Users\\RUNNER~1\\AppData\\Local\\Temp\\.maptitude-1788-d00d.ccp4"
  free_name
    Which is: "C:\\Users\\RUNNER~1\\AppData\\Local\\Temp\\.maptitude-1788-beef.ccp4"
Google Test trace:
test_map_io.cpp(1561): d00d
```

Case `d00d` plants a dangling symlink at the first candidate name; case `dead` plants a link onto an existing file and passed. The link was not replaced (the `is_symlink` and `read_symlink` checks after the failing line did not fail). So `std::fopen(name, "wx")` on Windows followed the dangling link, created the file it points to, and returned the link's name as reserved; `write_map` would then write the map through the link. POSIX refuses the name in both shapes.

**Files:**
- Modify: `src/MapIO.cpp` (include block and its comment at lines 30-40; the symlink paragraph of the doc comment ending at line 453; the create inside `detail::reserve_temporary_sibling` at lines 754-773)
- Modify: `CHANGELOG.md` (`## [Unreleased]`, end of `### Fixed`)
- Test: `tests/cpp/test_map_io.cpp` is not changed; the failing case above is the regression test.

**Mirror:** the POSIX branch it sits beside (`src/MapIO.cpp:754-773`): read the error once into a local, return on success, throw `GridError` with the same message shape on any error that is not a collision.

- [ ] **Step 1: Replace the include block and its comment**

Replace `src/MapIO.cpp:30-40` (from `// The exclusive create in MakeTemporarySibling takes no platform guard:` through the `#endif` after `#include <unistd.h>`) with:

```cpp
// The exclusive create in reserve_temporary_sibling is std::fopen's C11 "x"
// mode under POSIX and CreateFileW under Windows, where the "x" mode followed
// a dangling symlink at the candidate name (see MakeTemporarySibling). getpid
// also takes a guard -- MSVC has no <unistd.h> and declares _getpid() in
// <process.h> -- and ProcessId below is where it is settled. Both spellings are
// reached, because CMakeLists.txt builds this file into libmaptitude
// unconditionally and the release workflow builds a Windows wheel with MSVC.
#ifdef _WIN32
// NOMINMAX keeps <windows.h> from defining min and max macros over the
// std::max calls in this file.
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <process.h>
#include <windows.h>
#else
#include <unistd.h>
#endif
```

- [ ] **Step 2: Add the Windows paragraph to the doc comment**

In the doc comment above `MakeTemporarySibling`, immediately after the paragraph that ends `/// with errno 17, and the file the second pointed at is not truncated.`, insert:

```cpp
///
/// Windows needs its own create for that. On windows-latest, std::fopen's "x"
/// mode refused a link onto an existing file but followed a dangling one: it
/// created the file the link pointed to and returned the link's own name as
/// reserved, so the write would have gone through the link. CreateFileW with
/// CREATE_NEW and FILE_FLAG_OPEN_REPARSE_POINT opens a link rather than what it
/// points to, so an existing name of any kind, a dangling link included, fails
/// with ERROR_FILE_EXISTS and the loop draws again, as EEXIST makes it do
/// under POSIX.
```

- [ ] **Step 3: Give reserve_temporary_sibling a Windows create**

In `detail::reserve_temporary_sibling`, the existing block from the comment `// Narrowed into a named local rather than a temporary, so that no` through the closing brace of `if (failure != EEXIST) { ... }` becomes the `#else` branch, unchanged. Insert before it, directly after the line `std::filesystem::path candidate = dest.parent_path() / name.str();`:

```cpp
#ifdef _WIN32
        // FILE_FLAG_OPEN_REPARSE_POINT makes CREATE_NEW test the name itself,
        // so a symlink there, dangling or not, is a collision; see the doc
        // comment on MakeTemporarySibling. The last error is read once, before
        // anything else runs, for the reason the POSIX branch reads errno once.
        const HANDLE reserved = ::CreateFileW(
            candidate.c_str(), GENERIC_WRITE, 0, nullptr, CREATE_NEW,
            FILE_ATTRIBUTE_NORMAL | FILE_FLAG_OPEN_REPARSE_POINT, nullptr);
        const DWORD failure = ::GetLastError();
        if (reserved != INVALID_HANDLE_VALUE) {
            ::CloseHandle(reserved);
            return candidate;
        }
        if (failure != ERROR_FILE_EXISTS && failure != ERROR_ALREADY_EXISTS) {
            throw GridError(
                "Cannot write '" + dest.string() +
                "': cannot create a temporary beside it: " +
                std::error_code(static_cast<int>(failure),
                                std::system_category())
                    .message());
        }
#else
```

and after the closing brace of `if (failure != EEXIST) { ... }`, before the `for` loop's closing brace, add:

```cpp
#endif
```

`candidate.c_str()` is `const wchar_t*` on Windows, which is what `CreateFileW` takes. The POSIX lines between `#else` and `#endif` must be byte-for-byte what they were.

- [ ] **Step 4: Verify the POSIX build is unchanged**

```bash
git diff -U0 src/MapIO.cpp | grep -E '^[-+]' | grep -vE '^(\+\+\+|---)'
cmake --build /Users/johnss51/Development/cpp/maptitude/build-debug -j
(set -o pipefail; ctest --test-dir /Users/johnss51/Development/cpp/maptitude/build-debug -j8 --output-on-failure | tail -3); echo "ctest exit: $?"
```

Expected: the only `-` lines are the old include comment and block from lines 30-40, and every other diff line is an addition (so the POSIX create is untouched); the build succeeds; ctest passes every test (`100% tests passed`, one disabled) with `ctest exit: 0`. The Windows branch is first compiled and run by the CI job; the controller pushes and watches it.

- [ ] **Step 5: Add the CHANGELOG entry**

At the end of `### Fixed` under `## [Unreleased]`:

```markdown
- On Windows, `write_map` no longer follows a dangling symlink at its
  temporary's name. The exclusive create, `std::fopen`'s `"x"` mode, refused a
  symlink onto an existing file but followed one onto a missing file, creating
  that file and handing its link's name back as the temporary, where POSIX
  refuses the name in both cases. Windows now reserves the temporary with
  `CreateFileW` and `FILE_FLAG_OPEN_REPARSE_POINT`, which refuses any existing
  name. The new Windows CI job found it. Reaching it took write access to the
  destination's directory, the privilege to create symlinks, and a guess at
  the temporary's random name.
```

- [ ] **Step 6: Commit**

```bash
git add src/MapIO.cpp CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: refuse a dangling symlink at the temporary's name on Windows"
```
