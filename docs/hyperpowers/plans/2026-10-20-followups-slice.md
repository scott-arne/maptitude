# Follow-ups Slice Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Spec:** none. The requirements are the three follow-ups the owner asked on 2026-10-20 to have done "in one slice", listed under Background.

**Goal:** Stop the README naming a SWIG version that goes stale, measure the two remaining Windows shapes at `write_map`'s temporary name (a dangling directory symlink and a junction), and rewrite the uneven `src/MapIO.cpp` doc paragraph to name every measured shape.

**Architecture:** One implementation task changes the README and extends the existing reservation test with the two new shapes. A controller CI gate measures them on Windows. A last task, written now with its exact text, rewrites the doc paragraph once the measurement confirms the expected outcome; any other outcome goes to the owner.

**Tech Stack:** C++17, GoogleTest v1.15.2, MSVC on windows-latest, GitHub Actions.

## Background

After 0.6.4 (master `aa5bae0`, tag `v0.6.4`) three follow-ups were left, and the owner asked for all of them in one slice:

1. `README.md:42-43` says "CI builds with SWIG 4.5.1 (`pip install swig==4.5.1`)", which goes stale on the next pin change. The pin's one source is `SWIG_VERSION` in `.github/workflows/build-wheels.yml`, which the Windows C++ job already reads.
2. On Windows, two shapes at the temporary's candidate name are unmeasured: a dangling directory symlink, and a junction (a directory reparse point that needs no symlink privilege). `TEST(MapIoWriteTest, ReservationSkipsADirectoryAtTheCandidate)` (`tests/cpp/test_map_io.cpp:1609-1687`) covers a directory (`d1d1`) and a symlink onto one (`d2d2`); both are skipped on Windows since 0.6.4 because the reservation counts ERROR_ACCESS_DENIED as a collision when `GetFileAttributesW` finds something at the name.
3. The doc paragraph in `src/MapIO.cpp:465-479` is uneven: line 473 is a short line ("/// it happen under POSIX."), and it says "measured three shapes" with two more measured shapes after it.

## Global Constraints

- Work on branch `fix/followups-slice` from master `aa5bae0`, in the main checkout. Implementers do not push; the controller pushes and opens the PR.
- Never include a `Co-Authored-By` line or any AI attribution in commits.
- Before each commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- CHANGELOG entries go under a new `## [Unreleased]` heading above `## [0.6.4]` (Task 1 creates it); released sections are not edited.
- Build in the scratch tree `/tmp/claude-502/maptitude-slice`, configured by Task 1 and reused; always use that absolute path (the sandbox's `$TMPDIR` changes between calls). Do not create `build-debug`.
- Local paths: `OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal`, Python `/Users/johnss51/Development/cpp/maptitude/.venv/bin/python`.
- Comments state only what was measured or is true, wrap at 80 columns like their neighbours, and add no em dashes (existing ` -- ` may stay).

## Grounding

- Reservation test to extend: `tests/cpp/test_map_io.cpp:1609-1687` (`ReservationSkipsADirectoryAtTheCandidate`: local `RemoveAllOnExit` guard, `Case` table, `GTEST_SKIP` on Windows symlink privilege, `ADD_FAILURE` carrying the GridError text).
- Windows-only shell-out in a test: `tests/cpp/test_map_io.cpp:1689-1745` (`std::system` running icacls, with a skip when it fails).
- Reservation classification it exercises: `src/MapIO.cpp:783-825` (Windows branch).
- Doc paragraph to rewrite: `src/MapIO.cpp:465-479`.
- README build section: `README.md:38-56`.
- CHANGELOG entry shape: `CHANGELOG.md` `## [0.6.4]` section.

---

### Task 0: Create the feature branch (controller)

**Risk tier:** low — creates a local branch from a verified base; no files change and nothing is pushed.

- [ ] **Step 1: Verify the base and create the branch**

```bash
cd /Users/johnss51/Development/cpp/maptitude
test -z "$(git status --porcelain)" || { echo "FAIL: dirty tree"; exit 1; }
git switch master || exit 1
test "$(git rev-parse --short HEAD)" = "aa5bae0" || { echo "FAIL: local master is not aa5bae0"; exit 1; }
test "$(gh api repos/scott-arne/maptitude/git/refs/heads/master --jq .object.sha | cut -c1-7)" = "aa5bae0" || { echo "FAIL: remote master is not aa5bae0"; exit 1; }
echo "base ok"
git switch -c fix/followups-slice || exit 1
test "$(git branch --show-current)" = "fix/followups-slice" && echo "on fix/followups-slice"
```

Run it as one shell command, so a failed check exits before the branch is created.

Expected: `base ok` and `on fix/followups-slice`. Any `FAIL:` line: stop and report. (The remote check uses the HTTPS API because the sandbox's SSH proxy sometimes refuses `git fetch`.)

---

### Task 1: Point the README at the pin, and measure the two remaining shapes

**Risk tier:** high — extends a security regression test (the reservation's refusal to follow links) with a Windows-only shell-out, and its Windows result gates Task 3's claim.

**Files:**
- Modify: `README.md:42-43`
- Modify: `tests/cpp/test_map_io.cpp` (`ReservationSkipsADirectoryAtTheCandidate`, lines 1609-1687)
- Modify: `CHANGELOG.md` (new `## [Unreleased]` above `## [0.6.4]`)

**Interfaces:**
- Produces: the shapes `d3d3` (dangling directory symlink) and `d4d4` (junction, Windows only) in `ReservationSkipsADirectoryAtTheCandidate`. Task 2 reads that case's aggregate result on each Windows preset (Passed, Failed or Skipped); `SCOPED_TRACE` names a shape only when one of its assertions fails. Also CHANGELOG `## [Unreleased]` with `### Changed`, which Task 3 appends to.

**Mirror:** the test itself (`tests/cpp/test_map_io.cpp:1609-1687`) for structure; `:1689-1745` for a Windows-only `std::system` call with a skip.

- [ ] **Step 1: Configure and build the scratch tree; record the baseline**

```bash
cd /Users/johnss51/Development/cpp/maptitude
OPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal \
  cmake --preset debug -B /tmp/claude-502/maptitude-slice \
  -DPython3_EXECUTABLE=/Users/johnss51/Development/cpp/maptitude/.venv/bin/python
cmake --build /tmp/claude-502/maptitude-slice --target maptitude_tests -j
(set -o pipefail; ctest --test-dir /tmp/claude-502/maptitude-slice -C Debug -R '^MapIo' -j8 | tail -3); echo "ctest exit: $?"
```

Expected: `100% tests passed out of 70`, `ctest exit: 0`. (The Windows-only guard case does not exist on macOS.)

- [ ] **Step 2: README**

In `README.md`, replace

```
`-DMAPTITUDE_USE_STABLE_ABI=OFF`. CI builds with SWIG 4.5.1
(`pip install swig==4.5.1`). SWIG 4.4.0, which Ubuntu 26.04 ships as
```

with

```
`-DMAPTITUDE_USE_STABLE_ABI=OFF`. CI builds with the SWIG version pinned as
`SWIG_VERSION` in `.github/workflows/build-wheels.yml`; install that version
with `pip install swig==<version>`. SWIG 4.4.0, which Ubuntu 26.04 ships as
```

- [ ] **Step 3: Rewrite the test's opening comment**

In `ReservationSkipsADirectoryAtTheCandidate`, replace the first comment paragraph (from `// POSIX refuses an exclusive create over any existing name, a directory` through `// symlink onto one.`) with:

```cpp
    // POSIX refuses an exclusive create over any existing name, a directory
    // included, so the loop draws again. On Windows, CreateFileW with
    // CREATE_NEW fails over a directory with ERROR_ACCESS_DENIED, which the
    // reservation counts as a collision when something is at the name. The
    // shapes: a directory, a symlink onto one, a dangling directory symlink,
    // and, on Windows only, a junction. For each, the reservation must draw
    // the next name and leave the planted entry, and whatever it points to,
    // as they were.
```

Keep the second paragraph (about `ScratchPath` and the `RemoveAllOnExit` guard) as it is.

- [ ] **Step 4: Add the missing target and the shape table**

Immediately after `ASSERT_TRUE(std::filesystem::create_directory(real_dir));`, insert:

```cpp
    // The dangling link's target: removed up front and guarded, so a create
    // that followed the link on an earlier run cannot make it resolve.
    const std::filesystem::path missing_dir =
        dest.parent_path() /
        ("maptitude_candidate_missing_dir_" + std::to_string(TestProcessId()));
    std::filesystem::remove_all(missing_dir);
    const RemoveAllOnExit missing_dir_guard{missing_dir};
    ASSERT_FALSE(std::filesystem::exists(missing_dir))
        << "cannot clear the dangling link's target: " << missing_dir.string();
```

Replace the `Case` struct and the `cases` array:

```cpp
    struct Case {
        unsigned int value;
        const char* hex;
        bool as_link;
    };
    const Case cases[] = {
        {0xd1d1, "d1d1", false},
        {0xd2d2, "d2d2", true},
    };
```

with:

```cpp
    enum class Shape {
        Directory,
        DirectoryLink,
        DanglingDirectoryLink,
        Junction,
    };
    struct Case {
        unsigned int value;
        const char* hex;
        Shape shape;
    };
    const Case cases[] = {
        {0xd1d1, "d1d1", Shape::Directory},
#ifdef _WIN32
        {0xd4d4, "d4d4", Shape::Junction},
#endif
        {0xd2d2, "d2d2", Shape::DirectoryLink},
        {0xd3d3, "d3d3", Shape::DanglingDirectoryLink},
    };
```

(Execution amendment, Task 1 fix round 1: the junction runs before the link cases, with a comment saying why, because a link case's `GTEST_SKIP` on missing symlink privilege ends the whole test and a junction needs no privilege.)

- [ ] **Step 5: Plant by shape**

Replace the planting block, from `std::error_code plant_error;` through the closing `}` of its `if (c.as_link) { ... } else { ... }`, with:

```cpp
        std::error_code plant_error;
        switch (c.shape) {
        case Shape::Directory:
            std::filesystem::create_directory(planted, plant_error);
            break;
        case Shape::DirectoryLink:
        case Shape::DanglingDirectoryLink:
            std::filesystem::create_directory_symlink(
                c.shape == Shape::DirectoryLink ? real_dir : missing_dir,
                planted, plant_error);
#ifdef _WIN32
            // As in the symlink case: without SeCreateSymbolicLinkPrivilege
            // the link cannot be planted, which says nothing about the
            // reservation.
            if (plant_error) {
                GTEST_SKIP() << "cannot create a directory symlink here: "
                             << plant_error.message();
            }
#endif
            break;
        case Shape::Junction:
#ifdef _WIN32
        {
            // A junction needs no privilege, unlike a symlink. mklink is a
            // cmd.exe builtin, which std::system runs; make_preferred keeps
            // a forward slash from being read as a switch.
            const std::string mklink =
                "mklink /J \"" +
                std::filesystem::path(planted).make_preferred().string() +
                "\" \"" +
                std::filesystem::path(real_dir).make_preferred().string() +
                "\" >NUL";
            if (std::system(mklink.c_str()) != 0) {
                plant_error =
                    std::make_error_code(std::errc::operation_not_permitted);
            }
        }
#endif
            break;
        }
```

The existing `ASSERT_FALSE(plant_error) << "cannot plant " ...;` after it stays.

- [ ] **Step 6: Check each shape's entry and target after the reservation**

Replace

```cpp
        EXPECT_TRUE(std::filesystem::is_directory(planted))
            << "the planted directory is gone";
```

with

```cpp
        // The planted entry must still be the same kind of thing, pointing
        // where it pointed: a plain directory, or a link to the same target.
        const std::filesystem::file_status planted_status =
            std::filesystem::symlink_status(planted);
        switch (c.shape) {
        case Shape::Directory:
            EXPECT_EQ(planted_status.type(),
                      std::filesystem::file_type::directory)
                << "the planted directory was replaced";
            break;
        case Shape::DirectoryLink:
        case Shape::DanglingDirectoryLink: {
            EXPECT_TRUE(std::filesystem::is_symlink(planted_status))
                << "the planted link was replaced";
            // The error_code overload keeps a replaced link a failed check
            // here instead of an exception that ends the loop.
            std::error_code link_error;
            EXPECT_EQ(std::filesystem::read_symlink(planted, link_error),
                      c.shape == Shape::DirectoryLink ? real_dir
                                                      : missing_dir)
                << "the planted link now points elsewhere";
            break;
        }
        case Shape::Junction: {
#ifdef _MSC_VER
            // MSVC's standard library reports a junction as its own
            // file_type rather than as a symlink.
            EXPECT_EQ(planted_status.type(),
                      std::filesystem::file_type::junction)
                << "the planted junction was replaced";
            std::error_code target_error;
            EXPECT_TRUE(
                std::filesystem::equivalent(planted, real_dir, target_error))
                << "the planted junction now points elsewhere";
#endif
            break;
        }
        }
        EXPECT_TRUE(std::filesystem::is_empty(real_dir))
            << "the create went through a link into its target";
        EXPECT_FALSE(std::filesystem::exists(missing_dir))
            << "the create followed the dangling link and made its target";
```

`symlink_status` describes the planted entry itself rather than what it points to, so these checks fail if a link or junction was replaced by a plain directory; `read_symlink` and `equivalent` fail if it was re-pointed. `is_empty(real_dir)` and `exists(missing_dir)` catch a create that went through a link instead of being refused by it. The junction checks run only under MSVC and are proven able to fail in Task 2, since macOS cannot plant a junction.

- [ ] **Step 7: Build and run on macOS**

```bash
cmake --build /tmp/claude-502/maptitude-slice --target maptitude_tests -j
(set -o pipefail; ctest --test-dir /tmp/claude-502/maptitude-slice -C Debug -R '^MapIo' -j8 --output-on-failure | tail -3); echo "ctest exit: $?"
ctest --test-dir /tmp/claude-502/maptitude-slice -C Debug -R 'ReservationSkipsADirectoryAtTheCandidate' --output-on-failure | grep -E 'Passed|Failed'
git diff -U0 -- tests/cpp/test_map_io.cpp README.md | grep '^+' | grep -v '^+++' | awk 'length > 81'
```

Expected: `100% tests passed out of 70`, `ctest exit: 0`; the directory case `Passed` (on macOS it runs `d1d1`, `d2d2` and `d3d3`; if `d3d3` fails, stop and report: the POSIX premise for a dangling directory symlink is then wrong); the `awk` prints nothing.

- [ ] **Step 8: Prove the new checks can fail**

Temporarily insert, right after the `try { ... } catch ... { ... }` block inside the loop:

```cpp
        if (c.shape == Shape::DanglingDirectoryLink) {
            std::filesystem::create_directory(missing_dir);
        }
```

Rebuild, run `ctest --test-dir /tmp/claude-502/maptitude-slice -C Debug -R 'ReservationSkipsADirectoryAtTheCandidate' --output-on-failure`, and confirm it FAILS with "the create followed the dangling link and made its target" under the `d3d3` trace. Remove the inserted lines.

Then insert, at the same place:

```cpp
        if (c.shape == Shape::DirectoryLink) {
            std::filesystem::remove(planted);
            std::filesystem::create_directory(planted);
        }
```

Rebuild, run the same command, and confirm it FAILS with "the planted link was replaced" under the `d2d2` trace. Remove the inserted lines, rebuild, and confirm the case passes again. Do not commit either injection.

- [ ] **Step 9: CHANGELOG**

Insert above `## [0.6.4]`:

```markdown
## [Unreleased]

### Changed

- The README points at the `SWIG_VERSION` pin in `build-wheels.yml` instead of
  naming a SWIG version that goes stale at the next pin change.
- The reservation test also plants a dangling directory symlink, and on
  Windows a junction, at the temporary's candidate name, and checks that the
  reservation skips each without touching what it points to.

```

- [ ] **Step 10: Commit**

```bash
git add README.md tests/cpp/test_map_io.cpp CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "test: measure a dangling directory symlink and a junction at the candidate"
```

---

### Task 2: Windows CI gate (controller)

**Risk tier:** high — deletes a remote branch and force-deletes a local one (the throwaway injection branch, Step 5), which the rubric counts as destructive git operations; it also pushes the feature branch and opens the PR, and changes no code on the feature branch.

This task is a gate: Task 3 does not start until it has a result.

- [ ] **Step 1: Push and open the PR**

```bash
cd /Users/johnss51/Development/cpp/maptitude
git diff master..HEAD | python3 ~/.claude/scripts/realval-scan.py
git push -u origin fix/followups-slice
gh pr create --base master --head fix/followups-slice \
  --title "Follow-ups: README SWIG pin, two more Windows reservation shapes, MapIO doc" \
  --body "Points the README at the build-wheels.yml SWIG pin and measures a dangling directory symlink and a junction at the temporary's name on Windows. If Windows skips both, a follow-up commit rewrites the MapIO.cpp reservation paragraph to name every measured shape."
```

Expected: scan `hits: 0`. A push refused by the sandbox's SSH proxy is retried once, then run with the sandbox disabled. The PR body carries no AI attribution.

- [ ] **Step 2: Push a throwaway branch that retargets the junction**

Task 1's junction checks run only under MSVC, so their fault injection runs in CI, on a branch that is never merged and is deleted in Step 5. Branch from the pushed feature branch:

```bash
cd /Users/johnss51/Development/cpp/maptitude
git switch -c scratch/junction-injection || exit 1
```

In `ReservationSkipsADirectoryAtTheCandidate`, insert right after the `try { ... } catch ... { ... }` block inside the loop (where Task 1 Step 8 put its injections):

```cpp
#ifdef _WIN32
        if (c.shape == Shape::Junction) {
            // Throwaway: retarget the junction to another empty directory.
            const std::filesystem::path other = real_dir.string() + "_other";
            std::filesystem::create_directory(other);
            std::filesystem::remove(planted);
            const std::string retarget =
                "mklink /J \"" +
                std::filesystem::path(planted).make_preferred().string() +
                "\" \"" +
                std::filesystem::path(other).make_preferred().string() +
                "\" >NUL";
            std::system(retarget.c_str());
        }
#endif
```

Then, as one shell command:

```bash
cd /Users/johnss51/Development/cpp/maptitude
git add tests/cpp/test_map_io.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "test: retarget the junction after the reservation (throwaway, do not merge)" || exit 1
injection_sha=$(git rev-parse HEAD)
git push origin scratch/junction-injection || exit 1
gh workflow run cpp-tests.yml --repo scott-arne/maptitude --ref scratch/junction-injection || exit 1
injection_run=""
for i in $(seq 1 12); do
  injection_run=$(gh run list --repo scott-arne/maptitude --branch scratch/junction-injection --workflow cpp-tests.yml \
    --event workflow_dispatch --limit 5 \
    --json databaseId,headSha --jq ".[] | select(.headSha==\"${injection_sha}\") | .databaseId" | head -1)
  test -n "${injection_run}" && break
  sleep 10
done
test -n "${injection_run}" || { echo "FAIL: no dispatched run for ${injection_sha} after 2 minutes"; exit 1; }
echo "${injection_run}" > /tmp/claude-502/slice-injection-run-id
echo "injection run ${injection_run}"
git switch fix/followups-slice
```

Expected: scan `hits: 0`, `injection run <id>`, back on `fix/followups-slice`. The push has no `-u`, so no tracking section is written for a branch that is about to be deleted. A push refused by the SSH proxy is handled as in Step 1.

- [ ] **Step 3: Watch both runs**

```bash
head_sha=$(git rev-parse HEAD)
run_id=""
for i in $(seq 1 12); do
  run_id=$(gh run list --repo scott-arne/maptitude --branch fix/followups-slice --workflow cpp-tests.yml --limit 5 \
    --json databaseId,headSha --jq ".[] | select(.headSha==\"${head_sha}\") | .databaseId" | head -1)
  test -n "${run_id}" && break
  sleep 10
done
test -n "${run_id}" || { echo "FAIL: no cpp-tests run for ${head_sha} after 2 minutes"; exit 1; }
echo "${run_id}" > /tmp/claude-502/slice-run-id
injection_run=$(cat /tmp/claude-502/slice-injection-run-id)
test -n "${injection_run}" || { echo "FAIL: no injection run id recorded by Step 2"; exit 1; }
for r in "${run_id}" "${injection_run}"; do
  echo "== run ${r}"
  gh run watch "${r}" --repo scott-arne/maptitude --interval 60 > /dev/null; echo "watch exit: $?"
  gh run view "${r}" --repo scott-arne/maptitude --json jobs --jq '.jobs[] | "\(.name): \(.conclusion)"'
done
```

`--exit-status` is left off: a failing shape on the PR run is a possible outcome, and the injection run is meant to fail on Windows. The PR run's id is written to `/tmp/claude-502/slice-run-id` so Step 4, a separate shell, can read it.

- [ ] **Step 4: Read the directory case on both Windows presets, in both runs**

`gh run view --log` needs the sandbox host `results-receiver.actions.githubusercontent.com` declared as the only `allowed_domains` entry; retry once if refused.

```bash
for f in slice-run slice-injection-run; do
  r=$(cat /tmp/claude-502/${f}-id)
  test -n "${r}" || { echo "FAIL: no run id in /tmp/claude-502/${f}-id"; exit 1; }
  gh run view "${r}" --repo scott-arne/maptitude --log > /tmp/claude-502/${f}.log || exit 1
  for j in windows-x64-debug windows-x64-release; do
    echo "== ${f} ${j}"
    awk -F'\t' -v j="${j}" '$1==j && $2=="Run ctest from the preset"' /tmp/claude-502/${f}.log \
      | sed -E 's/^[^\t]*\t[^\t]*\t[0-9TZ:.-]+ //' \
      | grep -E 'Test +#[0-9]+: MapIoWriteTest\.ReservationSkipsADirectoryAtTheCandidate |threw instead|test_map_io.cpp\([0-9]+\): (d1d1|d2d2|d3d3|d4d4)|was replaced|points elsewhere|went through|made its target|tests passed|Skipped'
  done
done
```

Unknown: whether `d3d3` and `d4d4` are skipped as collisions on both Windows presets, validate via this step, before Task 3.

- [ ] **Step 5: Delete the throwaway branch**

Run this whatever Step 4 showed, once its logs are saved:

```bash
cd /Users/johnss51/Development/cpp/maptitude
git push origin --delete scratch/junction-injection
git branch -D scratch/junction-injection
gh api repos/scott-arne/maptitude/branches/scratch/junction-injection --silent 2>/dev/null && echo "FAIL: remote scratch branch still there" || echo "remote scratch branch gone"
```

`-D` because the branch was never merged: it holds only the injection commit. The PR run's logs and the injection run's logs stay in GitHub Actions after the branch is gone.

- [ ] **Step 6: Decide**

- Run Task 3 only if all of these hold: in the PR run, the directory case `Passed` (not `Skipped`) on both Windows presets and both Linux jobs pass; in the injection run, the directory case failed on both Windows presets with "the planted junction now points elsewhere" under the `d4d4` trace, and not with "the planted junction was replaced".
- Anything else (the case failing under `d3d3` or `d4d4` in the PR run, the case skipped, a Linux failure, the injection not failing or failing for another reason): stop and bring the log excerpts to the owner. No code change is pre-written for that outcome.

---

### Task 3: Rewrite the reservation paragraph to name every measured shape

**Risk tier:** low — comment and CHANGELOG text only, complete text below.

**Files:**
- Modify: `src/MapIO.cpp:465-479` (comments only)
- Modify: `CHANGELOG.md` (`## [Unreleased]` / `### Changed`)

- [ ] **Step 1: Replace the paragraph**

In `src/MapIO.cpp`, replace the whole doc-comment paragraph that begins `/// Windows needs its own create for that. On windows-latest, std::fopen's "x"` and ends `/// reported, not retried.` (the line before the next `///` blank line) with:

```cpp
/// Windows needs its own create for that. On windows-latest, std::fopen's "x"
/// mode refused a link onto an existing file but followed a dangling one: it
/// created the file the link pointed to and returned the link's own name as
/// reserved, so the write would have gone through the link. CreateFileW with
/// CREATE_NEW and FILE_FLAG_OPEN_REPARSE_POINT opens a link rather than what it
/// points to. The reservation tests measured seven shapes at the candidate
/// name on windows-latest, and each is skipped for the next name, as EEXIST
/// makes it happen under POSIX. A regular file, a link onto an existing file
/// and a dangling link are refused as an existing name. A directory and a
/// symlink onto one each made CREATE_NEW fail with ERROR_ACCESS_DENIED, so the
/// loop also counts that error as a collision when something exists at the
/// name; with nothing there it is a real refusal and is reported. A dangling
/// directory symlink and a junction are skipped as well; the tests show that
/// they are skipped, not which of those two rules catches them.
/// ERROR_FILE_EXISTS and ERROR_ALREADY_EXISTS are collisions, and any other
/// error is reported, not retried.
```

- [ ] **Step 2: Verify comment-only and width**

```bash
git diff -U0 -- src/MapIO.cpp | grep -E '^[-+]' | grep -vE '^(\+\+\+|---)' | grep -vE '^[-+]\s*///'
L=$(grep -n 'Windows needs its own create for that' src/MapIO.cpp | cut -d: -f1); awk -v s="$L" 'NR>=s && NR<s+20 && length > 80 {print NR": "length}' src/MapIO.cpp
```

Expected: both print nothing.

- [ ] **Step 3: CHANGELOG**

Append to the end of the `### Changed` list under `## [Unreleased]`:

```markdown
- The `src/MapIO.cpp` comment on the Windows reservation names all seven shapes
  the tests measured at the temporary's name, and no longer breaks a sentence
  across a short line.
```

- [ ] **Step 4: Commit**

```bash
git add src/MapIO.cpp CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: name every measured reservation shape on Windows"
```

---

### Task 4: Push Task 3 and confirm (controller)

**Risk tier:** standard — pushes the branch's last commit and reads CI; changes no code.

- [ ] **Step 1: Push and watch**

```bash
cd /Users/johnss51/Development/cpp/maptitude
git diff origin/fix/followups-slice..HEAD | python3 ~/.claude/scripts/realval-scan.py
git push origin fix/followups-slice
head_sha=$(git rev-parse HEAD)
run_id=""
for i in $(seq 1 12); do
  run_id=$(gh run list --repo scott-arne/maptitude --branch fix/followups-slice --workflow cpp-tests.yml --limit 5 \
    --json databaseId,headSha --jq ".[] | select(.headSha==\"${head_sha}\") | .databaseId" | head -1)
  test -n "${run_id}" && break
  sleep 10
done
test -n "${run_id}" || { echo "FAIL: no cpp-tests run for ${head_sha} after 2 minutes"; exit 1; }
gh run watch "${run_id}" --repo scott-arne/maptitude --exit-status --interval 60 > /dev/null; echo "watch exit: $?"
gh run view "${run_id}" --repo scott-arne/maptitude --json jobs --jq '.jobs[] | "\(.name): \(.conclusion)"'
```

Expected: scan `hits: 0`; all four jobs `success`, `watch exit: 0`.
