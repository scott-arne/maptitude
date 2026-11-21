# Windows Follow-ups Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Spec:** none. The requirements are the leftover list the owner asked on 2026-10-19 to have addressed in full, recorded under Background.

**Goal:** Close every leftover from the 0.6.3 Windows work: the source-build CMake floor, the duplicated SWIG pin, the redundant MSVC setup step, the stale comments and README wording, the reservation test's hygiene, and the unmeasured case of a directory at the temporary's name on Windows.

**Architecture:** A controller step creates the branch; four implementation tasks then change `pyproject.toml`, comments and docs, the reservation tests (adding a directory-at-the-candidate case), and the Windows C++ CI job. A controller CI gate runs the new directory case on Windows, and its per-shape outcome selects one of two pre-written variants of Task 6: a documentation-only update, or a Windows code fix with documentation and a guard test. A last controller task pushes Task 6 and confirms it on Windows.

**Tech Stack:** CMake 3.21+ presets, scikit-build-core 1.0.3, MSVC on windows-latest, GoogleTest v1.15.2, GitHub Actions.

## Background

After 0.6.3 (master `b951a39`, tag `v0.6.3`) the final review and the owner's follow-up question left this list. The owner asked for a plan that addresses all of it:

1. `pyproject.toml:36` says `cmake.version = ">=3.21"`, but the default stable-ABI build needs CMake 3.26: cmake-openeye's `OpenEyeSWIG.cmake` raises FATAL_ERROR for `STABLE_ABI` below 3.26 (measured on CMake 3.21.3 during the 0.6.3 work). A source install with a system CMake 3.21–3.25 is accepted and then fails at configure. The README already says 3.26. In this environment scikit-build-core's `get_requires_for_build_wheel()` currently returns `['cmake>=3.21', 'ninja>=1.5']`, read straight from that setting.
2. The owner's stale `build-debug` tree: resolved, the owner deleted `build-debug` on 2026-10-19. No task.
3. `SWIG_VERSION: "4.5.1"` is pinned in both `.github/workflows/cpp-tests.yml:16` and `.github/workflows/build-wheels.yml:17`, kept in sync only by a comment.
4. The Windows C++ job's `Setup MSVC dev environment` step (`ilammy/msvc-dev-cmd@v1`, `cpp-tests.yml:184-187`) is redundant for the Visual Studio generator, which locates MSVC itself, and the job env `FORCE_JAVASCRIPT_ACTIONS_TO_NODE24` (`cpp-tests.yml:173-175`) exists only for that action.
5. `src/MapIO.cpp:453` refers to `MAX_ATTEMPTS`, but the constant is `TEMPORARY_NAME_ATTEMPTS`; `src/MapIO.cpp:476-477` says a leftover temporary "is covered by the same EEXIST", POSIX-only wording.
6. What happens on Windows when a directory, or a link to one, sits at the temporary's name is unmeasured (`src/MapIO.cpp:472-473`; `CHANGELOG.md:68` in the released 0.6.3 entry, which is not edited). CreateFileW with CREATE_NEW and without FILE_FLAG_BACKUP_SEMANTICS most likely fails on a directory with ERROR_ACCESS_DENIED, which the code throws rather than retrying. Under POSIX an exclusive create over a directory is expected to return EEXIST and draw again.
7. `README.md:49-52` says configuring on CMake 3.21.3 succeeded but not that those checks were configure-only, on macOS.
8. In `TEST(MapIoWriteTest, ReservationSkipsASymlinkAtTheCandidateWhateverItResolvesTo)` (`tests/cpp/test_map_io.cpp:1537-1609`), the link-target line is 90 columns (`:1557`), and a failing `ASSERT_FALSE(link_error)` (`:1589`) returns before the planted files are removed.
9. Scratch build trees under `/tmp/claude-502`: resolved, already gone on 2026-10-19. No task.

## Global Constraints

- Work on branch `fix/windows-followups` from master `b951a39`, in the main checkout (the owner chose branch-in-place for the previous plan). Implementers do not push; the controller pushes and opens the PR.
- Never include a `Co-Authored-By` line or any AI attribution in commits.
- Before each commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- CHANGELOG entries go under a new `## [Unreleased]` heading above `## [0.6.3]` (Task 1 creates it, with `### Fixed`; later tasks add `### Changed` where named). Released sections are not edited.
- `build-debug` no longer exists and is not recreated. Build in the scratch tree `/tmp/claude-502/maptitude-followups`, configured once by the first task that needs it and reused after; use that absolute path (the sandbox's `$TMPDIR` changes between calls). Leave it in place at the end.
- Local paths: `OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal`, Python `/Users/johnss51/Development/cpp/maptitude/.venv/bin/python`.
- Comments explain why, in complete sentences, scoped to what was measured; no new em dashes (existing ` -- ` may stay).
- The wheel workflow (`build-wheels.yml`) keeps its behavior; only its SWIG comment changes.

## Grounding

- scikit-build-core config: `pyproject.toml:35-36`.
- CHANGELOG entry shape: `CHANGELOG.md` `## [0.6.3]` section (summary paragraph, then `### Fixed` and `### Added` prose bullets with the reason).
- Reservation doc comment: `src/MapIO.cpp:445-482`; reservation loop and Windows branch: `src/MapIO.cpp:775-833`.
- Reservation test shape (forced entropy, planted collision, assertions): `tests/cpp/test_map_io.cpp:1507-1535` (`ReservationSkipsATakenCandidateAndLeavesItUntouched`).
- Scratch-file RAII helper: `tests/cpp/test_map_io.cpp:262-283` (`ScratchPath`, removes its file before use and on scope exit, with `std::remove`, which does not remove directories on Windows).
- Windows-only skip with a reason: `tests/cpp/test_map_io.cpp:1579-1588`.
- Windows C++ job: `.github/workflows/cpp-tests.yml:155-260`; fail-loud shell step style: `cpp-tests.yml:241-257` (`Assert the Windows link configuration`).
- README build section: `README.md:38-56`.

---

### Task 0: Create the feature branch (controller)

**Risk tier:** low — creates a local branch from a verified base; no files change and nothing is pushed.

- [ ] **Step 1: Verify the base and create the branch**

```bash
cd /Users/johnss51/Development/cpp/maptitude
git status --short
git switch master
git fetch origin
test "$(git rev-parse HEAD)" = "$(git rev-parse origin/master)" && test "$(git rev-parse --short HEAD)" = "b951a39" && echo "base ok"
git switch -c fix/windows-followups
test "$(git branch --show-current)" = "fix/windows-followups" && echo "on fix/windows-followups"
```

Expected: `git status --short` prints nothing, then `base ok` and `on fix/windows-followups`. If the tree is dirty or master is not `b951a39`, stop and report. A `git fetch` refused by the sandbox's SSH proxy ("This proxy requires authentication") is retried once.

---

### Task 1: Raise the source-build CMake floor to 3.26

**Risk tier:** standard — changes what scikit-build-core requires for every source install.

**Files:**
- Modify: `pyproject.toml:36`
- Modify: `CHANGELOG.md` (new `## [Unreleased]` above `## [0.6.3]`)

**Interfaces:**
- Produces: `## [Unreleased]` with `### Fixed` in CHANGELOG.md, which Tasks 2, 3, 4 and 6 append to.

- [ ] **Step 1: Record the failing check**

```bash
cd /Users/johnss51/Development/cpp/maptitude
.venv/bin/python -c "from scikit_build_core.build import get_requires_for_build_wheel as g; print(g())"
```

Expected (the defect): `['cmake>=3.21', 'ninja>=1.5']`.

- [ ] **Step 2: Change the floor**

In `pyproject.toml`, replace `cmake.version = ">=3.21"` with `cmake.version = ">=3.26"`.

- [ ] **Step 3: Re-run the check**

Same command as Step 1. Expected: `['cmake>=3.26', 'ninja>=1.5']`. Any other output: stop and report it.

- [ ] **Step 4: Add the CHANGELOG entry**

Insert above `## [0.6.3]`:

```markdown
## [Unreleased]

### Fixed

- A source install asks for CMake 3.26 or newer. `pyproject.toml` asked
  scikit-build-core for 3.21, so a system CMake 3.21 to 3.25 was accepted and
  the configure then failed, because cmake-openeye refuses the default
  stable-ABI bindings below 3.26. The published wheels are unaffected.

```

- [ ] **Step 5: Commit**

```bash
git add pyproject.toml CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: ask scikit-build-core for the CMake the default build needs"
```

---

### Task 2: Correct the stale comments and README wording

**Risk tier:** low — comment and README text only, complete replacement text below; no code changes.

**Files:**
- Modify: `src/MapIO.cpp:453` and `:476-480` (comments only)
- Modify: `README.md:49-52`
- Modify: `CHANGELOG.md` (`## [Unreleased]` / `### Fixed`)

- [ ] **Step 1: Fix the constant's name**

In `src/MapIO.cpp`, in the doc comment line `/// The GridError at the bottom is what a run of MAX_ATTEMPTS collisions raises.`, replace `MAX_ATTEMPTS` with `TEMPORARY_NAME_ATTEMPTS`. Re-wrap only if the line then exceeds 80 columns.

- [ ] **Step 2: Make the leftover-temporary paragraph platform-neutral**

Replace the paragraph that begins `/// A temporary left behind by a crashed or killed run is covered by the same` (through `/// pid, is what makes that harmless.`) with:

```cpp
/// A temporary left behind by a crashed or killed run is covered by the same
/// collision -- skipped rather than truncated, as EEXIST under POSIX and as
/// ERROR_FILE_EXISTS or ERROR_ALREADY_EXISTS from CreateFileW on Windows --
/// which is what the old existence check was there for. Pids are reused, so the
/// name space a leftover sits in does not retire with the process that made it;
/// the exclusive create, not the pid, is what makes that harmless.
```

- [ ] **Step 3: Scope the README's CMake 3.21.3 sentence**

In `README.md`, replace

```
the configure on anything older. Configuring on CMake 3.21.3 succeeded with
`-DMAPTITUDE_USE_STABLE_ABI=OFF`, and for a C++-only build with
`-DMAPTITUDE_BUILD_PYTHON=OFF` (through the presets, also
`-DOPENEYE_USE_SHARED=OFF`).
```

with

```
the configure on anything older. On macOS, a configure with CMake 3.21.3
(configure only, not a build) succeeded with `-DMAPTITUDE_USE_STABLE_ABI=OFF`,
and for a C++-only build with `-DMAPTITUDE_BUILD_PYTHON=OFF` (through the
presets, also `-DOPENEYE_USE_SHARED=OFF`).
```

- [ ] **Step 4: Verify only comments and README text changed**

```bash
git diff -U0 -- src/MapIO.cpp | grep -E '^[-+]' | grep -vE '^(\+\+\+|---)' | grep -vE '^[-+]\s*///'
grep -n 'MAX_ATTEMPTS' src/MapIO.cpp
```

Expected: both print nothing (every changed line is a `///` comment, and `MAX_ATTEMPTS` no longer appears; `TEMPORARY_NAME_ATTEMPTS` does not contain that string).

- [ ] **Step 5: CHANGELOG entry**

Append to `### Fixed` under `## [Unreleased]`:

```markdown
- A comment in `src/MapIO.cpp` named the reservation's attempt limit
  `MAX_ATTEMPTS`; the constant is `TEMPORARY_NAME_ATTEMPTS`. The comment on
  leftover temporaries now names the Windows collision codes beside EEXIST,
  and the README says its CMake 3.21.3 checks were configure-only, on macOS.
```

- [ ] **Step 6: Commit**

```bash
git add src/MapIO.cpp README.md CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: correct the reservation comments and scope the CMake 3.21 note"
```

---

### Task 3: Reservation tests: scratch hygiene, and a directory at the candidate

**Risk tier:** standard — changes a security regression test and adds a measuring test whose Windows outcome selects Task 6's variant.

**Files:**
- Modify: `tests/cpp/test_map_io.cpp` (the symlink case at `:1537-1609`; a new case after it)
- Modify: `CHANGELOG.md` (`## [Unreleased]` / `### Fixed`)

**Interfaces:**
- Produces: `TEST(MapIoWriteTest, ReservationSkipsADirectoryAtTheCandidate)`, whose result on `windows-x64-debug` and `windows-x64-release` Task 5 reads.

**Mirror:** `tests/cpp/test_map_io.cpp:1507-1535` for the new case's shape; `:262-283` (`ScratchPath`) for the scratch files.

- [ ] **Step 1: Configure and build the scratch tree (first build task only)**

```bash
cd /Users/johnss51/Development/cpp/maptitude
OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal \
  cmake --preset debug -B /tmp/claude-502/maptitude-followups \
  -DPython3_EXECUTABLE=/Users/johnss51/Development/cpp/maptitude/.venv/bin/python
cmake --build /tmp/claude-502/maptitude-followups --target maptitude_tests -j
(set -o pipefail; ctest --test-dir /tmp/claude-502/maptitude-followups -C Debug -R '^MapIo' -j8 | tail -3); echo "ctest exit: $?"
```

Expected: `100% tests passed out of 69`, `ctest exit: 0` (the baseline).

- [ ] **Step 2: Move the symlink case's planted files onto ScratchPath**

In `ReservationSkipsASymlinkAtTheCandidateWhateverItResolvesTo`, replace from the comment `// The dangling target is removed up front and named per process: a file` through the closing `}` of the `std::ofstream planted(target, ...)` block with:

```cpp
    // Both files are ScratchPaths, so each is removed before use and on every
    // exit, including a failed ASSERT below. Removing the dangling target up
    // front matters: a file left there by a create that followed the link on
    // an earlier run would make the link resolve, and the case would pass
    // whichever create is used.
    ScratchPath absent_file(".absent_link_target");
    const std::filesystem::path absent(absent_file.Str());
    ASSERT_FALSE(std::filesystem::exists(absent))
        << "cannot clear the dangling link's target: " << absent.string();
    ScratchPath target_file(".link_target");
    const std::filesystem::path target(target_file.Str());
    {
        std::ofstream planted(target, std::ios::binary);
        planted << "target";
    }
```

Then, in the same test:
- in the `#ifdef _WIN32` skip block, delete the line `std::filesystem::remove(target);` (the ScratchPath now removes it);
- after the loop, delete the two lines `std::filesystem::remove(absent);` and `std::filesystem::remove(target);` at the end of the test (the `EXPECT_EQ(ReadBytesAt(target...` and `EXPECT_FALSE(std::filesystem::exists(absent))` checks stay).

The per-loop `std::filesystem::remove(reserved);` and `std::filesystem::remove(link);` stay. The links themselves are not ScratchPaths, because their names are fixed by `CandidateBeside`: a failed ASSERT inside the loop can still leave one `.maptitude-<pid>-<hex>` link in TempDir. It carries that run's pid, so no later run's leak counter or candidate name matches it; it is clutter, not interference.

- [ ] **Step 3: Add the directory case after the symlink case**

```cpp
TEST(MapIoWriteTest, ReservationSkipsADirectoryAtTheCandidate) {
    // POSIX refuses an exclusive create over any existing name, a directory
    // included, so the loop draws again. Windows creates through CreateFileW
    // with CREATE_NEW, whose result for a directory at the name was not
    // measured before this case; both shapes are covered: a directory, and a
    // symlink onto one.
    //
    // ScratchPath removes with std::remove, which leaves directories alone on
    // Windows, so the directories here get a remove_all guard of their own;
    // each guard runs on every exit, a failed ASSERT included.
    struct RemoveAllOnExit {
        std::filesystem::path path;
        ~RemoveAllOnExit() {
            std::error_code ignored;
            std::filesystem::remove_all(path, ignored);
        }
    };
    ScratchPath out(".ccp4");
    const std::filesystem::path dest(out.Str());
    const std::filesystem::path real_dir =
        dest.parent_path() /
        ("maptitude_candidate_dir_target_" + std::to_string(TestProcessId()));
    std::filesystem::remove_all(real_dir);
    const RemoveAllOnExit real_dir_guard{real_dir};
    ASSERT_TRUE(std::filesystem::create_directory(real_dir));

    struct Case {
        unsigned int value;
        const char* hex;
        bool as_link;
    };
    const Case cases[] = {
        {0xd1d1, "d1d1", false},
        {0xd2d2, "d2d2", true},
    };
    for (const Case& c : cases) {
        SCOPED_TRACE(c.hex);
        const std::filesystem::path planted = CandidateBeside(dest, c.hex);
        const std::filesystem::path free_name = CandidateBeside(dest, "beef");
        std::filesystem::remove_all(planted);
        std::filesystem::remove(free_name);
        const RemoveAllOnExit planted_guard{planted};
        const RemoveAllOnExit free_name_guard{free_name};
        std::error_code plant_error;
        if (c.as_link) {
            std::filesystem::create_directory_symlink(real_dir, planted,
                                                      plant_error);
#ifdef _WIN32
            // As in the symlink case: without SeCreateSymbolicLinkPrivilege
            // the link cannot be planted, which says nothing about the
            // reservation.
            if (plant_error) {
                GTEST_SKIP() << "cannot create a directory symlink here: "
                             << plant_error.message();
            }
#endif
        } else {
            std::filesystem::create_directory(planted, plant_error);
        }
        ASSERT_FALSE(plant_error) << "cannot plant " << planted.string()
                                  << ": " << plant_error.message();

        const std::vector<unsigned int> draws = {c.value, 0xbeef};
        std::size_t next = 0;
        std::filesystem::path reserved;
        try {
            reserved = detail::reserve_temporary_sibling(
                dest, [&] { return draws.at(next++); });
        } catch (const GridError& error) {
            ADD_FAILURE() << "the reservation threw instead of drawing again: "
                          << error.what();
        }

        EXPECT_EQ(reserved, free_name);
        EXPECT_EQ(next, 2u);
        EXPECT_TRUE(std::filesystem::is_directory(planted))
            << "the planted directory is gone";
    }
}
```

`remove_all` on a directory symlink removes the link, not the directory it points to. The guards are declared after the paths they clean, so `planted` and `free_name` (the reserved file, when the reservation succeeds) are removed at the end of each iteration, and `real_dir` at the end of the test. The `catch` turns a thrown `GridError` into a recorded failure that prints its message, so the Windows log shows which error CreateFileW returned; Task 5 reads that message.

- [ ] **Step 4: Run the map I/O cases on macOS**

```bash
cmake --build /tmp/claude-502/maptitude-followups --target maptitude_tests -j
(set -o pipefail; ctest --test-dir /tmp/claude-502/maptitude-followups -C Debug -R '^MapIo' -j8 --output-on-failure | tail -3); echo "ctest exit: $?"
git diff -U0 -- tests/cpp/test_map_io.cpp | grep '^+' | grep -v '^+++' | awk 'length > 81'
grep -c 'maptitude_link_target_' tests/cpp/test_map_io.cpp
```

Expected: `100% tests passed out of 70`, `ctest exit: 0` (69 plus the new case, which passes on POSIX if the exclusive create returns EEXIST for a directory; if it fails on macOS, stop and report the failure output, because the POSIX premise is then wrong). The `awk` prints nothing (no added line exceeds 80 columns; 81 allows for the diff's `+`). The `grep -c` prints `0` (the 90-column `maptitude_link_target_` line is gone).

- [ ] **Step 5: Prove the hygiene fix on a failed ASSERT**

GoogleTest's `TempDir()` reads `TEST_TMPDIR` before `TMPDIR`, so pinning it gives the check a fixed directory to look in. Temporarily insert `ASSERT_TRUE(false) << "fault injection";` immediately after the `ASSERT_FALSE(link_error) ...;` statement in the symlink case, then:

```bash
rm -rf /tmp/claude-502/followups-gtest-tmp && mkdir -p /tmp/claude-502/followups-gtest-tmp
cmake --build /tmp/claude-502/maptitude-followups --target maptitude_tests -j
TEST_TMPDIR=/tmp/claude-502/followups-gtest-tmp ctest --test-dir /tmp/claude-502/maptitude-followups -C Debug -R 'ReservationSkipsASymlink' --output-on-failure | grep -E 'fault injection|Failed|Passed'
ls /tmp/claude-502/followups-gtest-tmp | grep -c 'link_target' || true
ls -a /tmp/claude-502/followups-gtest-tmp | grep -c '^\.maptitude-' || true
```

Expected: the case FAILS with "fault injection"; the first count is `0`: the first loop iteration had planted both target files, and the ScratchPaths removed them on the failed ASSERT's early return (under the old hand-made names it would be `1`, the leaked `maptitude_link_target_<pid>`). The second count is `1`, the iteration's symlink, which is not a ScratchPath and so is left behind; it is the positive control showing that the test wrote to the pinned directory, without which a `0` above would prove nothing. If it is `0`, stop and report: `TEST_TMPDIR` was not honored. After reading both counts, `rm -rf /tmp/claude-502/followups-gtest-tmp` removes the positive-control link with the directory. Then remove the inserted line, rebuild, and confirm the case passes. Do not commit the inserted line.

- [ ] **Step 6: CHANGELOG entry**

Append to `### Fixed` under `## [Unreleased]`:

```markdown
- The symlink reservation test keeps its planted files in self-removing scratch
  paths, so a failed assertion no longer leaves them behind. A new test plants
  a directory, and a symlink onto one, at the temporary's candidate name and
  checks that the reservation skips it as it skips a file.
```

- [ ] **Step 7: Commit**

```bash
git add tests/cpp/test_map_io.cpp CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "test: keep the symlink case's files self-removing and measure a directory at the candidate"
```

---

### Task 4: Windows C++ job: one SWIG pin, no MSVC setup action

**Risk tier:** high — changes what the job that holds OIDC credentials installs (the SWIG version now comes from another file), though not its permissions or secret use; its effect is verified only by Task 5's CI run.

**Files:**
- Modify: `.github/workflows/cpp-tests.yml` (top-level `env`; the `windows` job's `env`, `Setup MSVC dev environment` and `Install SWIG` steps)
- Modify: `.github/workflows/build-wheels.yml:14-16` (comment only)
- Modify: `CHANGELOG.md` (`## [Unreleased]`, new `### Changed`)

**Mirror:** `.github/workflows/cpp-tests.yml:241-257` for a fail-loud shell step.

- [ ] **Step 1: Remove the second pin**

In `cpp-tests.yml`, delete these three lines from the top-level `env`:

```yaml
  # The Windows job builds from the presets, which build the Python bindings,
  # so it needs SWIG. Same pin as build-wheels.yml.
  SWIG_VERSION: "4.5.1"
```

- [ ] **Step 2: Read the pin from build-wheels.yml**

Replace the `Install SWIG` step with:

```yaml
      # build-wheels.yml holds the one SWIG pin. Reading it here, rather than
      # repeating it, keeps this job building with the SWIG the wheels use.
      # The checkout may carry CRLF line endings, so they are stripped first.
      - name: Install SWIG
        run: |
          set -euo pipefail
          SWIG_VERSION="$(tr -d '\r' < .github/workflows/build-wheels.yml \
            | sed -n 's/^  SWIG_VERSION: "\(.*\)"$/\1/p')"
          test -n "${SWIG_VERSION}" || {
            echo "FAIL: no SWIG_VERSION in build-wheels.yml"
            exit 1
          }
          echo "SWIG ${SWIG_VERSION}, from build-wheels.yml"
          python -m pip install "swig==${SWIG_VERSION}"
```

- [ ] **Step 3: Drop the MSVC setup action**

Delete the `Setup MSVC dev environment` step (the `- name: Setup MSVC dev environment` line, its `uses: ilammy/msvc-dev-cmd@v1`, `with:` and `arch: x64` lines, and the blank line after). Delete the job-level `env:` block with its comment and `FORCE_JAVASCRIPT_ACTIONS_TO_NODE24: true` line (it exists only for that action). The Visual Studio generator finds MSVC through vswhere, so the job then builds the way a developer in an ordinary shell would.

- [ ] **Step 4: Point the build-wheels comment at the reader**

In `build-wheels.yml`, replace

```yaml
  # One SWIG for every platform and every run. The generated maptitude.py must
  # come from the same SWIG as the compiled extension, and an unpinned
  # install changes the build whenever SWIG publishes a release.
```

with

```yaml
  # One SWIG for every platform and every run. The generated maptitude.py must
  # come from the same SWIG as the compiled extension, and an unpinned
  # install changes the build whenever SWIG publishes a release. cpp-tests.yml
  # reads this line to pin its Windows job, so keep its exact shape.
```

- [ ] **Step 5: Verify locally**

```bash
cd /Users/johnss51/Development/cpp/maptitude
tr -d '\r' < .github/workflows/build-wheels.yml | sed -n 's/^  SWIG_VERSION: "\(.*\)"$/\1/p'
sed 's/$/\r/' .github/workflows/build-wheels.yml | tr -d '\r' | sed -n 's/^  SWIG_VERSION: "\(.*\)"$/\1/p'
.venv/bin/python -c "import yaml; d=yaml.safe_load(open('.github/workflows/cpp-tests.yml')); w=d['jobs']['windows']; print(sorted(d['env'])); print('env' in w); print([s.get('name', s.get('uses')) for s in w['steps']])"
grep -c 'SWIG_VERSION' .github/workflows/cpp-tests.yml
```

Expected: `4.5.1` twice (plain and CRLF); `['GCS_BUCKET', 'OPENEYE_VERSION']`; `False`; a step list with no `Setup MSVC dev environment`; and a grep count of `6`, every one of them a line of the new `Install SWIG` step (confirm with `grep -n SWIG_VERSION .github/workflows/cpp-tests.yml`).

- [ ] **Step 6: CHANGELOG entry**

Under `## [Unreleased]`, after `### Fixed`, add:

```markdown
### Changed

- The Windows C++ job reads its SWIG version from `build-wheels.yml` instead of
  repeating the pin, so the two cannot drift, and no longer runs an MSVC
  environment action that the Visual Studio generator does not need.

```

- [ ] **Step 7: Commit**

```bash
git add .github/workflows/cpp-tests.yml .github/workflows/build-wheels.yml CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "ci: read the Windows job's SWIG pin from build-wheels and drop the MSVC action"
```

---

### Task 5: Windows CI gate (controller)

**Risk tier:** standard — pushes a feature branch and opens a PR; changes no code.

This task is the controller's and is a gate: Task 6 does not start until it has a result.

- [ ] **Step 1: Push and open the PR**

```bash
cd /Users/johnss51/Development/cpp/maptitude
git diff master..HEAD | python3 ~/.claude/scripts/realval-scan.py
git push -u origin fix/windows-followups
gh pr create --base master --head fix/windows-followups \
  --title "Windows follow-ups: CMake floor, one SWIG pin, reservation tests" \
  --body "Addresses the 0.6.3 leftovers; the Windows run of ReservationSkipsADirectoryAtTheCandidate decides the last change."
```

Expected: scan `hits: 0`; the push succeeds (retry once on the SSH proxy refusal); `gh pr create` prints the PR URL. The PR body carries no AI attribution.

- [ ] **Step 2: Find the run for the pushed commit and watch it**

```bash
head_sha=$(git rev-parse HEAD)
sleep 15
run_id=$(gh run list --branch fix/windows-followups --workflow cpp-tests.yml --limit 5 \
  --json databaseId,headSha --jq ".[] | select(.headSha==\"${head_sha}\") | .databaseId" | head -1)
echo "run ${run_id}"
gh run watch "${run_id}" --interval 60 > /dev/null; echo "watch exit: $?"
gh run view "${run_id}" --json jobs --jq '.jobs[] | "\(.name): \(.conclusion)"'
```

`--exit-status` is left off on purpose: a failing directory case is one of the expected outcomes. Expected: all four jobs reach `Run ctest from the preset`. On both Windows jobs the configure, the cache assertion and the build must succeed (that validates Task 4: SWIG from the read pin, MSVC found without the action, and Task 3's new test compiling with MSVC). If any of those fail, it is a Task 3 or Task 4 defect: stop and triage it before Task 6. The Linux jobs must pass.

- [ ] **Step 3: Pull the Windows logs and record each shape's result**

`gh run view --log` needs the sandbox host `results-receiver.actions.githubusercontent.com` declared (as the only `allowed_domains` entry); retry once if the sandbox refuses it.

```bash
gh run view "${run_id}" --log > /tmp/claude-502/followups-run.log
for j in windows-x64-debug windows-x64-release; do
  echo "== ${j}"
  awk -F'\t' -v j="${j}" '$1==j && $2=="Run ctest from the preset"' /tmp/claude-502/followups-run.log \
    | sed -E 's/^[^\t]*\t[^\t]*\t[0-9TZ:.-]+ //' \
    | sed -n '/Test #[0-9]*: MapIoWriteTest.ReservationSkipsADirectoryAtTheCandidate/,/Test #[0-9]*: /p;/Start [0-9]*: MapIoWriteTest.ReservationSkipsADirectoryAtTheCandidate/,/\[  \(PASSED\|FAILED\|SKIPPED\) \]/p' \
    | grep -E 'ReservationSkipsADirectory|threw instead|Access is denied|test_map_io.cpp\([0-9]+\): (d1d1|d2d2)|SKIPPED|Passed|Failed'
done
```

Unknown: the outcome of `ReservationSkipsADirectoryAtTheCandidate` for each shape on both Windows presets, validate via this step's log record, before Task 6a or 6b.

Record, in the SDD ledger, for each Windows preset and each shape (`d1d1` = a directory, `d2d2` = a symlink onto a directory): `skipped as collision` (the case passed, or no failure carries that shape's trace), `threw: <message>` (a failure under that shape's `Google Test trace` line), or `case skipped` (the GTEST_SKIP for the link shape).

- [ ] **Step 4: Select Task 6's variant**

- Both shapes `skipped as collision` on both presets (the case Passed, not Skipped): run **Task 6a**.
- On both presets, `d1d1` `threw:` with a message ending in `Access is denied.`, and `d2d2` either `skipped as collision` or `threw:` with the same ending: run **Task 6b**, and note which of the two link outcomes was seen; Task 6b's wording depends on it.
- Anything else (a different error text, a skipped case, the presets disagreeing, the case failing on Linux): stop and bring the log excerpt to the owner.

---

### Task 6a: Record the measured Windows result (if Task 5 selected it)

**Risk tier:** low — comment and CHANGELOG text only, complete text below.

**Files:**
- Modify: `src/MapIO.cpp` (the doc paragraph beginning `/// Windows needs its own create for that.`; comments only)
- Modify: `include/maptitude/detail/MapIOHelpers.h:16-17` (doc comment only)
- Modify: `CHANGELOG.md` (`## [Unreleased]` / `### Fixed`)

- [ ] **Step 1: Replace the unmeasured sentence in MapIO.cpp**

In that paragraph, replace the sentence `A directory at the name, or a link to one, was not measured.` (it spans two comment lines) with `A directory at the name, and a symlink onto one, are skipped the same way; the reservation tests measured both on windows-latest.` Re-wrap the paragraph to 80 columns.

- [ ] **Step 2: Name directories in the declaration's contract**

In `MapIOHelpers.h`, replace

```cpp
/// from @p entropy once per attempt. A candidate that already exists -- a plain
/// file, or a symbolic link whatever it resolves to -- is skipped for a fresh
```

with

```cpp
/// from @p entropy once per attempt. A candidate that already exists -- a plain
/// file, a directory, or a symbolic link whatever it resolves to -- is skipped
/// for a fresh
```

and re-wrap the rest of that paragraph to 80 columns.

- [ ] **Step 3: CHANGELOG entry**

Append to the end of the `### Fixed` list under `## [Unreleased]` (before `### Changed`):

```markdown
- What `write_map`'s reservation does on Windows when a directory, or a symlink
  onto one, sits at the temporary's name is now measured: it skips the name and
  draws another, as it does under POSIX. The reservation's documented contract
  now names directories.
```

- [ ] **Step 4: Verify and commit**

```bash
git diff -U0 -- src/MapIO.cpp include/maptitude/detail/MapIOHelpers.h | grep -E '^[-+]' | grep -vE '^(\+\+\+|---)' | grep -vE '^[-+]\s*///'
git add src/MapIO.cpp include/maptitude/detail/MapIOHelpers.h CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: record the measured Windows result for a directory at the candidate"
```

Expected: the first command prints nothing; scan `hits: 0`.

---

### Task 6b: Treat a directory at the candidate as a collision on Windows (if Task 5 selected it)

**Risk tier:** high — changes how `write_map` classifies a failed create of the file it later renames over the user's destination, in code only CI compiles.

**Files:**
- Modify: `src/MapIO.cpp` (the Windows branch of `detail::reserve_temporary_sibling`, the comment above it, and the doc paragraph beginning `/// Windows needs its own create for that.`)
- Modify: `include/maptitude/detail/MapIOHelpers.h:16-17` (doc comment only)
- Modify: `tests/cpp/test_map_io.cpp` (one new Windows-only case after `ReservationSkipsADirectoryAtTheCandidate`)
- Modify: `CHANGELOG.md` (`## [Unreleased]` / `### Fixed`)

**Interfaces:**
- Consumes: Task 5's per-shape record, which selects the wording in Steps 2, 3 and 6.

**Mirror:** the existing Windows branch at `src/MapIO.cpp:783-807`; `tests/cpp/test_map_io.cpp` `ReservationGivesUpOnceEveryDrawHasCollided` for a case that expects `GridError`.

The regression for the fix itself is Task 3's `ReservationSkipsADirectoryAtTheCandidate`, whose Task 5 failure is the RED evidence; Task 7's run is the GREEN.

- [ ] **Step 1: Classify access-denied by whether the name exists**

In the Windows branch, replace

```cpp
        if (failure != ERROR_FILE_EXISTS && failure != ERROR_ALREADY_EXISTS) {
```

with

```cpp
        // CREATE_NEW over a directory fails with ERROR_ACCESS_DENIED rather
        // than a collision code (measured on windows-latest), so access-denied
        // counts as a collision when something is at the name. With nothing
        // there it is a real refusal and is reported, so a directory the
        // process cannot create files in still fails on the first draw.
        const bool collision =
            failure == ERROR_FILE_EXISTS || failure == ERROR_ALREADY_EXISTS ||
            (failure == ERROR_ACCESS_DENIED &&
             ::GetFileAttributesW(candidate.c_str()) !=
                 INVALID_FILE_ATTRIBUTES);
        if (!collision) {
```

`failure` was read before this call, so `GetFileAttributesW` cannot disturb it.

- [ ] **Step 2: Update the comment above the branch**

In the comment beginning `// FILE_FLAG_OPEN_REPARSE_POINT makes CREATE_NEW test the name itself,`, replace `Only ERROR_FILE_EXISTS and ERROR_ALREADY_EXISTS are` and its continuation `collisions; any other error is reported rather than retried.` with `ERROR_FILE_EXISTS and ERROR_ALREADY_EXISTS are collisions, and so is ERROR_ACCESS_DENIED when something is at the name (see below); any other error is reported rather than retried.` Re-wrap to 80 columns.

- [ ] **Step 3: Update the doc paragraph, by Task 5's link outcome**

In the paragraph beginning `/// Windows needs its own create for that.`, replace from `A directory at the name, or a link to one, was not` through the end of the paragraph (`/// as the collision; any other error is reported, not retried.`) with the variant matching Task 5's record.

If `d2d2` also threw `Access is denied.`:

```cpp
/// A directory at the name, and a symlink onto one, each made CREATE_NEW fail
/// with ERROR_ACCESS_DENIED on windows-latest, so the loop also counts that
/// error as a collision when something exists at the name; with nothing there
/// it is a real refusal and is reported. ERROR_FILE_EXISTS and
/// ERROR_ALREADY_EXISTS are collisions as before, and any other error is
/// reported, not retried.
```

If `d2d2` was `skipped as collision`:

```cpp
/// A directory at the name made CREATE_NEW fail with ERROR_ACCESS_DENIED on
/// windows-latest, while a symlink onto a directory was already skipped as a
/// collision. The loop therefore also counts ERROR_ACCESS_DENIED as a
/// collision when something exists at the name; with nothing there it is a
/// real refusal and is reported. ERROR_FILE_EXISTS and ERROR_ALREADY_EXISTS
/// are collisions as before, and any other error is reported, not retried.
```

- [ ] **Step 4: Name directories in the declaration's contract**

In `MapIOHelpers.h`, replace

```cpp
/// from @p entropy once per attempt. A candidate that already exists -- a plain
/// file, or a symbolic link whatever it resolves to -- is skipped for a fresh
```

with

```cpp
/// from @p entropy once per attempt. A candidate that already exists -- a plain
/// file, a directory, or a symbolic link whatever it resolves to -- is skipped
/// for a fresh
```

and re-wrap the rest of that paragraph to 80 columns. The `@throws` line ("a reason other than an existing entry") then holds on Windows too, which it did not for a directory before this fix.

- [ ] **Step 5: Add a guard against an over-broad fix**

After `ReservationSkipsADirectoryAtTheCandidate`, add:

```cpp
#ifdef _WIN32
TEST(MapIoWriteTest, ReservationReportsAccessDeniedWhenNothingIsAtTheCandidate) {
    // Access-denied counts as a collision only when something exists at the
    // name. A directory that refuses new files must still fail on the first
    // draw, not after TEMPORARY_NAME_ATTEMPTS draws as "no free temporary
    // name". This passed before the fix too; it is here to fail if the fix
    // ever treats every ERROR_ACCESS_DENIED as a collision.
    const std::filesystem::path dir =
        std::filesystem::path(::testing::TempDir()) /
        ("maptitude_no_add_file_" + std::to_string(TestProcessId()));
    std::filesystem::remove_all(dir);
    ASSERT_TRUE(std::filesystem::create_directory(dir));
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() {
            // The deny entry goes first, or it could block the removal.
            const std::string allow = "icacls \"" + path.string() +
                                      "\" /remove:d *S-1-1-0 >NUL 2>&1";
            std::system(allow.c_str());
            std::error_code ignored;
            std::filesystem::remove_all(path, ignored);
        }
    } const cleanup{dir};
    // Deny "write data / add file" (WD) to Everyone (S-1-1-0); a deny entry
    // applies to an elevated runner account as well.
    const std::string deny =
        "icacls \"" + dir.string() + "\" /deny *S-1-1-0:(WD) >NUL 2>&1";
    if (std::system(deny.c_str()) != 0) {
        GTEST_SKIP() << "icacls could not deny file creation in "
                     << dir.string();
    }

    const std::filesystem::path dest = dir / "out.ccp4";
    std::size_t draws = 0;
    try {
        detail::reserve_temporary_sibling(dest, [&] {
            ++draws;
            return 0xa11du;
        });
        FAIL() << "expected GridError for a directory that refuses new files";
    } catch (const GridError& error) {
        const std::string what = error.what();
        EXPECT_NE(what.find("cannot create a temporary beside it"),
                  std::string::npos)
            << what;
    }
    EXPECT_EQ(draws, 1u) << "a real refusal was retried as a collision";
}
#endif
```

- [ ] **Step 6: CHANGELOG entry**

Append to the end of the `### Fixed` list under `## [Unreleased]` (before `### Changed`), using the variant matching Task 5's record.

If `d2d2` also threw:

```markdown
- On Windows, `write_map` skips a directory, or a symlink onto one, at its
  temporary's name and draws another name, as it does under POSIX. CreateFileW
  failed on both with ERROR_ACCESS_DENIED, which the reservation reported as an
  error, so the write failed. Access-denied now counts as a collision when
  something exists at the name and is still reported when nothing does.
```

If `d2d2` was already skipped:

```markdown
- On Windows, `write_map` skips a directory at its temporary's name and draws
  another name, as it does under POSIX. CreateFileW failed there with
  ERROR_ACCESS_DENIED, which the reservation reported as an error, so the write
  failed; a symlink onto a directory was already skipped. Access-denied now
  counts as a collision when something exists at the name and is still
  reported when nothing does.
```

- [ ] **Step 7: Verify the POSIX build is unchanged and commit**

```bash
git diff -U0 -- src/MapIO.cpp include/maptitude/detail/MapIOHelpers.h | grep -E '^[-+]' | grep -vE '^(\+\+\+|---)' | grep -vE '^[-+]\s*(///|//)'
cmake --build /tmp/claude-502/maptitude-followups --target maptitude_tests -j
(set -o pipefail; ctest --test-dir /tmp/claude-502/maptitude-followups -C Debug -R '^MapIo' -j8 --output-on-failure | tail -3); echo "ctest exit: $?"
git add src/MapIO.cpp include/maptitude/detail/MapIOHelpers.h tests/cpp/test_map_io.cpp CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: skip a directory at the temporary's name on Windows"
```

Expected: the first command prints only the removed `if (failure != ERROR_FILE_EXISTS && failure != ERROR_ALREADY_EXISTS) {` line and the added `const bool collision = ...` lines and `if (!collision) {`, all inside the `#ifdef _WIN32` branch; `100% tests passed out of 70` (the new case is Windows-only), `ctest exit: 0`; scan `hits: 0`.

---

### Task 7: Confirm Task 6 on Windows (controller)

**Risk tier:** standard — pushes the branch's last commit and reads CI; changes no code.

- [ ] **Step 1: Push and watch**

```bash
cd /Users/johnss51/Development/cpp/maptitude
git diff origin/fix/windows-followups..HEAD | python3 ~/.claude/scripts/realval-scan.py
git push origin fix/windows-followups
head_sha=$(git rev-parse HEAD)
sleep 15
run_id=$(gh run list --branch fix/windows-followups --workflow cpp-tests.yml --limit 5 \
  --json databaseId,headSha --jq ".[] | select(.headSha==\"${head_sha}\") | .databaseId" | head -1)
gh run watch "${run_id}" --exit-status --interval 60 > /dev/null; echo "watch exit: $?"
gh run view "${run_id}" --json jobs --jq '.jobs[] | "\(.name): \(.conclusion)"'
```

Expected: scan `hits: 0`; all four jobs `success`, `watch exit: 0`.

- [ ] **Step 2: Confirm the cases ran, not skipped**

Download the log as in Task 5 Step 3 (same `allowed_domains` note) to `/tmp/claude-502/followups-run-final.log`, then:

```bash
for j in windows-x64-debug windows-x64-release; do
  echo "== ${j}"
  awk -F'\t' -v j="${j}" '$1==j && $2=="Run ctest from the preset"' /tmp/claude-502/followups-run-final.log \
    | sed -E 's/^[^\t]*\t[^\t]*\t[0-9TZ:.-]+ //' \
    | grep -E 'Test +#[0-9]+: MapIoWriteTest\.Reservation(SkipsADirectoryAtTheCandidate|ReportsAccessDeniedWhenNothingIsAtTheCandidate|SkipsASymlinkAtTheCandidateWhateverItResolvesTo) |tests passed'
done
```

Expected on both presets: each listed case `Passed` (not `Skipped`; after Task 6a the access-denied case does not exist and is not expected), and `100% tests passed`. A `Skipped` access-denied case means icacls could not deny file creation on the runner: report it rather than counting the guard as run.
