# Map I/O Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Spec:** `docs/hyperpowers/specs/2026-08-31-maptitude-map-io-design.md` — binding authority. Where this plan and the spec disagree, the spec governs; raise the conflict rather than silently picking one.

**Goal:** Give maptitude a C++ map reader and writer that preserve the CCP4/MRC header records `OEReadGrid` and `OEWriteGrid` discard — the `ORIGIN` placement and the symmetry block — expose both through SWIG, and retire the hand-rolled Python loaders that currently stand in for them.

**Architecture:** `read_map` calls `OEReadGrid` for the payload and then parses the 1024-byte header itself for the four records the toolkit drops, correcting the grid's placement by moving its midpoint. `write_map` calls `OEWriteGrid` onto a temporary sibling of the destination, patches the two records back into that file's header, re-reads and compares it against the grid in memory, and only then renames it onto the caller's path. Neither function recomputes spacing, node count or axis order: §2.1 measures that the reader already gets all three right, and §2.4 measures that the one patch an earlier draft applied to them was a silent corruption.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1.0 (`oegrid`), SWIG 4.5.0, CMake, GoogleTest v1.15.2, pytest.

## Global Constraints

> **Controller: this section must be delivered with every task brief.** `scripts/task-brief` slices from one `## Task N` heading to the next, so a constraint that lives only here never reaches an implementer unless you paste it.

- **OpenEye Toolkits 2026.1.0 is the sole supported version.** Headers are under
  `/Users/johnss51/Support/openeye/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal/include/`.
  Read them rather than guessing a signature.
- **Compatibility budget: free rein, pre-1.0.** Breaking changes are expected.
  Raising on inputs previously accepted silently is in budget. **No shims, no
  deprecation layers, no dual code paths.** Breaks are recorded in the CHANGELOG
  against a minor version bump.
- **Version and changelog:** the phase ends with `vrzn bump minor -y` and a
  CHANGELOG entry (Task 8). Do not hand-edit version strings; `vrzn` owns them.
  A `vrzn.toml` exists and configures nine locations.
- **The C++ symop entry point is `Maptitude::SymOp::ParseAll(const std::string&)`,
  returning `std::vector<SymOp>` and throwing `SymOpError`.** `parse_symops` is a
  Python-only wrapper (`swig/maptitude.i:1405`, body `return list(SymOp.ParseAll(text))`).
  Where the spec says "`parse_symops`" in a C++ context, it means `SymOp::ParseAll`.
- **`NearlyEqual` in `src/Grid.cpp:265-267` is inside an anonymous namespace
  (closed at `:269`) and cannot be linked from a new translation unit.** `MapIO`
  gets its own comparison, and per §6 the grid-level comparison is a named
  function declared in `include/maptitude/MapIO.h` so a C++ test can call it
  directly with two deliberately different grids.
- **The OpenEye I/O free functions live in `namespace OESystem`** — call them
  `OESystem::OEReadGrid(...)`, `OESystem::OEWriteGrid(...)`,
  `OESystem::OEIsWriteableGrid(...)`, as `tests/cpp/test_grid_io.cpp:30` already
  does. `OEIsWriteableGrid` has two overloads, `(unsigned int)` and
  `(const std::string&)`; §4 step 1 requires the **string** one, which takes a
  whole filename.
- **`OESkewGrid` exposes no getter for the `nx/ny/nz` passed to `SetUnitCell`.**
  Copying a grid must use the copy constructor (`OESystem::OESkewGrid copy(grid);`);
  reconstructing geometry from getters cannot recover those three values.
- **Naming, split by linkage.** Classes and methods are `PascalCase`.
  External-linkage free functions declared in `include/maptitude/*.h` are
  `lower_snake_case`. Internal-linkage helpers in an anonymous namespace or
  `static` in `src/*.cpp` are `PascalCase` (19 such helpers to 5 exceptions in
  the current tree). File-static helpers under `tests/cpp` are `PascalCase`.
  Constants and enumerators are `CAPITAL_SNAKE_CASE`. Variables are
  `lower_snake_case`.
- **Comments justify themselves.** Explain why, not what. Doxygen/RST-compatible
  block comments on public C++ declarations; RST-style docstrings on Python.
  No emojis anywhere. No attribution lines, no text implying AI assistance, no
  `Co-Authored-By`.
- **Branch:** `master` is the default branch. Do not push. Do not commit this
  plan or the spec — both live under `docs/hyperpowers/`, which `.gitignore`
  excludes at `:329-330`.
- **The ruff-on-edit hook is advisory.** Do not run `ruff --fix` across the
  repository and do not reformat code the task did not touch. Read its output
  and satisfy it for lines you wrote.

### Build and test commands

```bash
cmake --preset local-debug            # defined in CMakeUserPresets.json
cmake --build build-debug -j          # NOT `cmake --build --preset local-debug`
ctest --test-dir build-debug --output-on-failure
.venv/bin/python -m pytest tests/python -q
```

A full configure-and-build is about two minutes; an incremental build is far less.

**Check the failure count at a task boundary, never a particular total.**
`gtest_discover_tests` registers one ctest entry per `TEST(...)`, so the total
moves whenever a task adds one. Before the phase starts the suite is 304 passed
of 305 registered, with `118 - InterpolationTiming.OpenEyeVersusMaptitudeOn1d26`
disabled; pytest is 139 passed, 5 warnings. Record the registered count at the
start of a task with:

```bash
ctest --test-dir build-debug -N | /usr/bin/tail -1
```

**`cmake --build` does not make C++ or SWIG changes visible to `.venv/bin/python`.**
Before quoting any pytest result for a change under `src/`, `include/` or
`swig/`, run:

```bash
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
```

That rebuild has a side effect that must be undone: it regenerates the tracked
file `python/maptitude/maptitude.py` using `.venv/bin/swig` (4.4.1) instead of
`/opt/homebrew/bin/swig` (4.5.0). Restore it with:

```bash
touch swig/maptitude.i
cmake --build build-debug -j
```

and confirm line 2 of `python/maptitude/maptitude.py` reads `# Version 4.5.0`
before committing. `python/maptitude/maptitude.py` is a build output that git
tracks; it must be staged with any `swig/maptitude.i` change.

---

## File structure

| File | Responsibility | Task |
|---|---|---|
| `include/maptitude/MapIO.h` | `OriginSource`, `MapFile`, `read_map`, `write_map`, `compare_written_map`, `MAP_VERIFY_TOL` | 1, 4 |
| `src/MapIO.cpp` | Header parsing, origin resolution, symop block handling, the write/patch/verify/rename sequence | 1, 2, 4 |
| `CMakeLists.txt:64-73` | Add `src/MapIO.cpp` to `MAPTITUDE_SOURCES` | 1 |
| `tests/cpp/CMakeLists.txt:11-27` | Add `test_map_io.cpp` to `maptitude_tests` | 1 |
| `tests/cpp/test_map_io.cpp` | Read pins, synthetic header variants, error cases, write round trips, verify-seam pairs | 1, 2, 4 |
| `swig/maptitude.i` | `MapIO.h` include, `OriginSource` enum, `MapFile` out-typemap, `read_map`/`write_map` declarations and Python wrappers, scoped-enum range typemaps | 3, 5, 7 |
| `python/maptitude/__init__.py` | Re-export the new names; `OriginSource` shim class | 3, 5 |
| `tests/python/test_map_io.py` | Python read and write tests, enum range checks | 3, 5, 7 |
| `benchmarks/helpers.py` | Delete `load_mrc_grid`, `extract_ccp4_symops`, `load_ccp4_grid` | 6 |
| `tests/python/conftest.py:8-15` | Delete the `benchmarks/` `sys.path` inversion | 6 |
| `benchmarks/bench_accuracy.py`, `bench_fc_density.py`, `bench_scoring.py`, `tests/python/test_validation.py` | Move four call sites onto `read_map` | 6 |
| `CHANGELOG.md` | The 0.5.0 entry | 8 |

---

## Task 1: The read path

**Risk tier:** standard — a new public header, a new translation unit, two CMake edits, and the header-parsing core the rest of the phase builds on.

**Files:**
- Create: `include/maptitude/MapIO.h`
- Create: `src/MapIO.cpp`
- Create: `tests/cpp/test_map_io.cpp`
- Modify: `CMakeLists.txt:64-73` (source list)
- Modify: `tests/cpp/CMakeLists.txt:11-27` (test source list)

**Interfaces:**
- Consumes: `Maptitude::GridError`, `Maptitude::SymOpError` (`include/maptitude/Error.h:36`, `:45`); `Maptitude::SymOp::ParseAll` (`include/maptitude/SymOp.h:65`); `Maptitude::get_grid_params`, `Maptitude::get_unit_cell` (`include/maptitude/Grid.h:79`, `:89`); `OESystem::OEReadGrid(const std::string&, OESystem::OESkewGrid&)`.
- Produces:
  - `enum class Maptitude::OriginSource { ORIGIN_RECORD, NXSTART };`
  - `struct Maptitude::MapFile { std::unique_ptr<OESystem::OESkewGrid> grid; std::string symops; };` with out-of-line default constructor, move constructor, move assignment and destructor.
  - `Maptitude::MapFile Maptitude::read_map(const std::string& path, OriginSource tiebreak = OriginSource::ORIGIN_RECORD);`

`MAP_VERIFY_TOL` belongs to the write path and is produced by Task 4, not here.

- [ ] **Step 1: Write `include/maptitude/MapIO.h`**

`OESkewGrid` is forward-declared, not included — every other header in
`include/maptitude/` does the same and none of them includes `<oegrid.h>`. A
`std::unique_ptr` to an incomplete type needs its destructor instantiated where
the type is complete, so `MapFile`'s special members are declared here and
defined in `src/MapIO.cpp`.

```cpp
/**
 * @file MapIO.h
 * @brief CCP4/MRC map reading and writing that preserves the header records
 *        the OpenEye grid I/O discards.
 *
 * OEReadGrid returns the payload and the cell but drops the MRC2000 ORIGIN
 * record and the symmetry block; OEWriteGrid emits neither. Both are needed to
 * place an EM map correctly and to keep a crystallographic map's symmetry with
 * it, so this module reads and writes them alongside the toolkit calls.
 */
#ifndef MAPTITUDE_MAPIO_H
#define MAPTITUDE_MAPIO_H

#include <memory>
#include <string>

namespace OESystem {
class OESkewGrid;
}

namespace Maptitude {

/// Which header record wins when both encode a nonzero origin.
enum class OriginSource {
    ORIGIN_RECORD,  ///< Header words 50-52, the MRC2000 ORIGIN.
    NXSTART         ///< Words 5-7, as the reader already applied them.
};

/// The contents of a map file: the density carrier and its symmetry text.
///
/// The carrier holds cell edges, cell angles and the space group natively,
/// so this bundle adds only what OEReadGrid discards.
struct MapFile {
    MapFile();
    MapFile(MapFile&& other) noexcept;
    MapFile& operator=(MapFile&& other) noexcept;
    ~MapFile();

    std::unique_ptr<OESystem::OESkewGrid> grid;
    std::string symops;  ///< Empty when the file carries no symmetry block.
};

/**
 * @brief Read a CCP4 or MRC map, preserving the records OEReadGrid drops.
 *
 * @param path Map file to read.
 * @param tiebreak Which record wins when ORIGIN and NxSTART both encode a
 *        nonzero, differing origin. Ignored when at most one is nonzero.
 * @return The grid, positioned at the file's origin, and its symmetry text.
 * @throws GridError if the file cannot be read or its header cannot be parsed.
 * @throws SymOpError if the symmetry block is present and does not parse.
 */
MapFile read_map(const std::string& path,
                 OriginSource tiebreak = OriginSource::ORIGIN_RECORD);

}  // namespace Maptitude

#endif  // MAPTITUDE_MAPIO_H
```

- [ ] **Step 2: Add the two build-system entries, and stub the new source**

Create `src/MapIO.cpp` with nothing but the include, in this same step:

```cpp
#include "maptitude/MapIO.h"
```

The stub is not ceremony. CMake resolves `MAPTITUDE_SOURCES` at configure time
and errors with `Cannot find source file: src/MapIO.cpp` before it ever invokes
the compiler, so naming the file in the source list without creating it makes
Step 4 fail at configure — which proves nothing about the declarations. With the
stub in place Step 4 fails where it is supposed to, at the link. Step 5 replaces
the file wholesale; the include also gets the header compiled on its own once,
which catches a header that only builds because a test happened to include
something first.

In `CMakeLists.txt`, insert `src/MapIO.cpp` into `MAPTITUDE_SOURCES` after
`src/GridOps.cpp` (currently line 72), so the list reads:

```cmake
    src/GridOps.cpp
    src/MapIO.cpp
    src/SpatialIndex.cpp
```

In `tests/cpp/CMakeLists.txt`, add `test_map_io.cpp` to `add_executable(maptitude_tests ...)`
immediately after `test_grid_io.cpp` (currently line 25):

```cmake
    test_grid_io.cpp
    test_map_io.cpp
    test_input_validation.cpp
```

- [ ] **Step 3: Write the failing test file `tests/cpp/test_map_io.cpp`**

These are the Tier 2 read pins from §2.1, plus the Tier 1 placement check. Every
number here is a measured value from the spec's §2.1 table, not a derivation.

```cpp
/**
 * @file test_map_io.cpp
 * @brief Read and write pins for the CCP4/MRC map I/O path.
 *
 * The values pinned here come from the measurement table in section 2.1 of the
 * map I/O design, taken against OpenEye 2026.1.0. They are pins in the Tier 2
 * sense: they record what the toolkit and this module actually do on the
 * committed fixtures, so a change in either shows up as a failure here rather
 * than as a silently relocated map.
 */

#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

#include <oegrid.h>
#include <oesystem.h>

#include "maptitude/Error.h"
#include "maptitude/Grid.h"
#include "maptitude/MapIO.h"
#include "maptitude/SymOp.h"

#include "fixtures.h"

using namespace Maptitude;
using namespace MaptitudeTest;

namespace {

std::string AssetPath(const std::string& name) {
    return std::string(MAPTITUDE_TEST_ASSET_DIR) + "/" + name;
}

std::string DataPath(const std::string& name) {
    return std::string(MAPTITUDE_TEST_DATA_DIR) + "/" + name;
}

/// One row of the section 2.1 read table.
///
/// `name` is resolved against a directory at use, not stored as a pointer into
/// a temporary: `AssetPath(...).c_str()` in an aggregate initializer would
/// dangle the moment the initialization's full expression ended.
struct ReadPin {
    const char* name;         ///< Fixture file name.
    bool in_data_dir;         ///< True for tests/data, false for the asset dir.
    unsigned int dim[3];      ///< Node count per axis.
    double cell[3];           ///< Declared cell edges (Angstroms).
    double spacing[3];        ///< Node interval per axis (Angstroms).
    unsigned int space_group; ///< ISPG as the carrier reports it.
    std::size_t symop_count;  ///< Number of 80-byte records in the block.
    const char* symop_first;  ///< First record, stripped.
    const char* symop_second; ///< Second record, stripped; "" when there is one.
    double node0[3];          ///< Position of element 0 after read_map.
};

std::vector<std::string> SplitLines(const std::string& text) {
    std::vector<std::string> lines;
    std::size_t start = 0;
    while (start <= text.size() && !text.empty()) {
        const std::size_t end = text.find('\n', start);
        if (end == std::string::npos) {
            lines.push_back(text.substr(start));
            break;
        }
        lines.push_back(text.substr(start, end - start));
        start = end + 1;
    }
    return lines;
}

}  // namespace

TEST(MapIoReadTest, PinsTheFiveFixtures) {
    const ReadPin pins[] = {
        {"1d26_2fofc.ccp4", false,
         {49u, 49u, 25u},
         {43.3, 43.3, 24.52},
         {0.902083, 0.902083, 1.021667},
         96u, 8u, "x,y,z", "-y+1/2,x+1/2,z+3/4",
         {0.0, 0.0, 0.0}},
        {"340d_2fofc.ccp4", false,
         {61u, 61u, 37u},
         {43.18, 43.18, 25.12},
         {0.719667, 0.719667, 0.697778},
         96u, 8u, "x,y,z", "-y+1/2,x+1/2,z+3/4",
         {0.0, 0.0, 0.0}},
        {"3q9g_2fofc.ccp4", false,
         {37u, 37u, 61u},
         {32.867, 32.867, 55.413},
         {0.912972, 0.912972, 0.92355},
         98u, 16u, "x,y,z", "-y,x+1/2,z+1/4",
         {0.0, 0.0, 0.0}},
        {"390_emd_30342_A_z4.mrc", false,
         {90u, 82u, 64u},
         {99.057, 90.153, 70.119},
         {1.113, 1.113, 1.113},
         0u, 0u, "", "",
         {145.825, 112.825, 120.517}},
        // test_map.ccp4 is load-bearing: the only fixture whose NC differs from
        // its NX, and the only one with a nonzero NxSTART. It is also the only
        // one that can tell cell / NX apart from cell / (dim - 1).
        //
        // Its ISPG is 146 even though tests/data/make_test_map.py:50 calls
        // SetSpaceGroup(1), which section 9 measures to write ISPG 1: the
        // committed file predates the generator's current form. Pin the 146 the
        // file carries. Regenerating it to agree with its generator would move
        // the space-group pins underneath the tests that read them.
        {"test_map.ccp4", true,
         {21u, 21u, 21u},
         {21.0, 21.0, 21.0},
         {0.5, 0.5, 0.5},
         146u, 0u, "", "",
         {-5.0, -5.0, -5.0}},
    };

    for (const ReadPin& pin : pins) {
        SCOPED_TRACE(pin.name);
        const std::string path =
            pin.in_data_dir ? DataPath(pin.name) : AssetPath(pin.name);
        const MapFile map = read_map(path);
        ASSERT_TRUE(map.grid);

        EXPECT_EQ(map.grid->GetXDim(), pin.dim[0]);
        EXPECT_EQ(map.grid->GetYDim(), pin.dim[1]);
        EXPECT_EQ(map.grid->GetZDim(), pin.dim[2]);

        const UnitCellParams cell = get_unit_cell(*map.grid);
        EXPECT_NEAR(cell.a, pin.cell[0], 1e-3);
        EXPECT_NEAR(cell.b, pin.cell[1], 1e-3);
        EXPECT_NEAR(cell.c, pin.cell[2], 1e-3);
        EXPECT_NEAR(cell.alpha, 90.0, 1e-4);
        EXPECT_NEAR(cell.beta, 90.0, 1e-4);
        EXPECT_NEAR(cell.gamma, 90.0, 1e-4);

        const GridParams gp = get_grid_params(*map.grid);
        EXPECT_NEAR(gp.x_spacing, pin.spacing[0], 1e-5);
        EXPECT_NEAR(gp.y_spacing, pin.spacing[1], 1e-5);
        EXPECT_NEAR(gp.z_spacing, pin.spacing[2], 1e-5);

        EXPECT_NEAR(gp.x_origin, pin.node0[0], 1e-3);
        EXPECT_NEAR(gp.y_origin, pin.node0[1], 1e-3);
        EXPECT_NEAR(gp.z_origin, pin.node0[2], 1e-3);

        EXPECT_EQ(map.grid->GetSpaceGroup(), pin.space_group);

        if (pin.symop_count == 0u) {
            EXPECT_TRUE(map.symops.empty());
        } else {
            const std::vector<std::string> lines = SplitLines(map.symops);
            ASSERT_EQ(lines.size(), pin.symop_count);
            EXPECT_EQ(lines[0], pin.symop_first);
            EXPECT_EQ(lines[1], pin.symop_second);
            EXPECT_EQ(SymOp::ParseAll(map.symops).size(), pin.symop_count);
        }
    }
}

TEST(MapIoReadTest, PlacesTheEmMapAtItsOriginRecord) {
    // The one fixture with a nonzero ORIGIN. OEReadGrid never consults that
    // record (section 2.1), so a bare read lands 145 A away; this is the whole
    // reason read_map exists.
    OESystem::OESkewGrid bare;
    ASSERT_TRUE(OESystem::OEReadGrid(AssetPath("390_emd_30342_A_z4.mrc"), bare));
    const GridParams bare_gp = get_grid_params(bare);
    EXPECT_NEAR(bare_gp.x_origin, 0.0, 1e-3);

    const MapFile map = read_map(AssetPath("390_emd_30342_A_z4.mrc"));
    const GridParams gp = get_grid_params(*map.grid);
    EXPECT_NEAR(gp.x_origin, 145.825, 1e-3);
    EXPECT_NEAR(gp.y_origin, 112.825, 1e-3);
    EXPECT_NEAR(gp.z_origin, 120.517, 1e-3);
}

TEST(MapIoReadTest, MovesRatherThanResamplesTheEmPayload) {
    // The ORIGIN correction adds a constant to GetMid, so every voxel value is
    // untouched. A resample would change them.
    OESystem::OESkewGrid bare;
    ASSERT_TRUE(OESystem::OEReadGrid(AssetPath("390_emd_30342_A_z4.mrc"), bare));
    const MapFile map = read_map(AssetPath("390_emd_30342_A_z4.mrc"));

    ASSERT_EQ(map.grid->GetSize(), bare.GetSize());
    const float* moved = map.grid->GetValues();
    const float* original = bare.GetValues();
    for (unsigned int i = 0; i < bare.GetSize(); ++i) {
        ASSERT_EQ(moved[i], original[i]) << "voxel " << i;
    }
}
```

- [ ] **Step 4: Run the tests and confirm they fail to build**

```bash
cmake --preset local-debug
cmake --build build-debug -j
```

Expected: configure succeeds — Step 2's stub is what makes that true — the three
new files all compile, and the link of `maptitude_tests` fails with an undefined
symbol for
`Maptitude::read_map(std::string const&, Maptitude::OriginSource)`, because the
stub declares it through the header and defines nothing. A compile error in a
file this task did not touch is a different problem; say so rather than folding
it into this step's expected failure.

- [ ] **Step 5: Replace the `src/MapIO.cpp` stub with the read path**

```cpp
#include "maptitude/MapIO.h"

#include "maptitude/Error.h"
#include "maptitude/Grid.h"
#include "maptitude/SymOp.h"

#include <oechem.h>
#include <oegrid.h>

#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace Maptitude {

namespace {

/// A CCP4/MRC header is exactly 1024 bytes, followed by NSYMBT bytes of
/// symmetry records and then the payload.
constexpr std::size_t CCP4_HEADER_BYTES = 1024;

/// Symmetry records are fixed-width and space-padded, with no separator.
constexpr std::size_t SYMOP_RECORD_BYTES = 80;

// Word indices are 1-based, as the CCP4 specification numbers them.
constexpr std::size_t WORD_NCSTART = 5;
constexpr std::size_t WORD_NSYMBT = 24;
constexpr std::size_t WORD_ORIGIN = 50;
constexpr std::size_t WORD_MACHST = 54;

/// The four records OEReadGrid discards or never exposes.
struct MapHeader {
    std::int32_t nxstart[3] = {0, 0, 0};
    std::int32_t nsymbt = 0;
    float origin[3] = {0.0f, 0.0f, 0.0f};
    bool byte_swapped = false;  ///< File byte order differs from this host's.
};

bool HostIsLittleEndian() {
    const std::uint32_t probe = 1u;
    unsigned char first = 0u;
    std::memcpy(&first, &probe, 1);
    return first == 1u;
}

std::uint32_t Swap32(const std::uint32_t value) {
    return ((value & 0x000000FFu) << 24) | ((value & 0x0000FF00u) << 8) |
           ((value & 0x00FF0000u) >> 8) | ((value & 0xFF000000u) >> 24);
}

std::uint32_t RawWord(const std::string& header, const std::size_t word) {
    std::uint32_t value = 0u;
    std::memcpy(&value, header.data() + (word - 1u) * 4u, 4);
    return value;
}

std::int32_t WordAsInt(const std::string& header, const std::size_t word,
                       const bool swapped) {
    const std::uint32_t raw = swapped ? Swap32(RawWord(header, word))
                                      : RawWord(header, word);
    std::int32_t value = 0;
    std::memcpy(&value, &raw, 4);
    return value;
}

float WordAsFloat(const std::string& header, const std::size_t word,
                  const bool swapped) {
    const std::uint32_t raw = swapped ? Swap32(RawWord(header, word))
                                      : RawWord(header, word);
    float value = 0.0f;
    std::memcpy(&value, &raw, 4);
    return value;
}

/// Read the fixed 1024-byte header, or throw naming what was wrong with it.
std::string ReadRawHeader(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw GridError("Cannot open map file '" + path + "'");
    }
    std::string header(CCP4_HEADER_BYTES, '\0');
    in.read(&header[0], static_cast<std::streamsize>(CCP4_HEADER_BYTES));
    if (in.gcount() != static_cast<std::streamsize>(CCP4_HEADER_BYTES)) {
        throw GridError("Map file '" + path + "' is shorter than a " +
                        std::to_string(CCP4_HEADER_BYTES) +
                        "-byte CCP4 header");
    }
    return header;
}

/// MACHST's first byte is 0x44 for a little-endian writer and 0x11 for a
/// big-endian one. Files written by tools that leave it zero are read in host
/// order, which is what the toolkit does with them too.
bool FileIsBigEndian(const std::string& header) {
    const unsigned char stamp =
        static_cast<unsigned char>(header[(WORD_MACHST - 1u) * 4u]);
    return stamp == 0x11u;
}

MapHeader ParseHeader(const std::string& raw) {
    MapHeader header;
    header.byte_swapped = FileIsBigEndian(raw) == HostIsLittleEndian();
    for (std::size_t axis = 0; axis < 3; ++axis) {
        header.nxstart[axis] =
            WordAsInt(raw, WORD_NCSTART + axis, header.byte_swapped);
        header.origin[axis] =
            WordAsFloat(raw, WORD_ORIGIN + axis, header.byte_swapped);
    }
    header.nsymbt = WordAsInt(raw, WORD_NSYMBT, header.byte_swapped);
    return header;
}

bool AnyNonzero(const std::int32_t (&values)[3]) {
    return values[0] != 0 || values[1] != 0 || values[2] != 0;
}

bool AnyNonzero(const float (&values)[3]) {
    return values[0] != 0.0f || values[1] != 0.0f || values[2] != 0.0f;
}

std::string Strip(const std::string& text) {
    const std::size_t first = text.find_first_not_of(" \t\r\n\f\v");
    if (first == std::string::npos) {
        return std::string();
    }
    const std::size_t last = text.find_last_not_of(" \t\r\n\f\v");
    return text.substr(first, last - first + 1u);
}

/// Turn the raw fixed-width block into the newline-delimited text SymOp::ParseAll
/// accepts. The parser rejects the raw block outright, so the join is required
/// rather than cosmetic.
std::string ReadSymopBlock(const std::string& path, const MapHeader& header) {
    if (header.nsymbt == 0) {
        return std::string();
    }
    if (header.nsymbt < 0 ||
        header.nsymbt % static_cast<std::int32_t>(SYMOP_RECORD_BYTES) != 0) {
        throw GridError("Map file '" + path + "' declares NSYMBT " +
                        std::to_string(header.nsymbt) +
                        ", which is not a non-negative multiple of " +
                        std::to_string(SYMOP_RECORD_BYTES));
    }

    const std::size_t block_bytes = static_cast<std::size_t>(header.nsymbt);
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw GridError("Cannot reopen map file '" + path +
                        "' to read its symmetry block");
    }
    in.seekg(static_cast<std::streamoff>(CCP4_HEADER_BYTES));
    std::string block(block_bytes, '\0');
    in.read(&block[0], static_cast<std::streamsize>(block_bytes));
    if (in.gcount() != static_cast<std::streamsize>(block_bytes)) {
        throw GridError("Map file '" + path + "' declares NSYMBT " +
                        std::to_string(header.nsymbt) +
                        " but ends before the symmetry block does");
    }

    std::string joined;
    for (std::size_t offset = 0; offset < block_bytes;
         offset += SYMOP_RECORD_BYTES) {
        const std::string record =
            Strip(block.substr(offset, SYMOP_RECORD_BYTES));
        if (record.empty()) {
            continue;
        }
        if (!joined.empty()) {
            joined += '\n';
        }
        joined += record;
    }
    return joined;
}

}  // namespace

MapFile::MapFile() = default;
MapFile::MapFile(MapFile&& other) noexcept = default;
MapFile& MapFile::operator=(MapFile&& other) noexcept = default;
MapFile::~MapFile() = default;

MapFile read_map(const std::string& path, const OriginSource tiebreak) {
    MapFile result;
    result.grid.reset(new OESystem::OESkewGrid());
    if (!OESystem::OEReadGrid(path, *result.grid)) {
        throw GridError("OEReadGrid could not read map file '" + path + "'");
    }

    const std::string raw = ReadRawHeader(path);
    const MapHeader header = ParseHeader(raw);

    // Spacing, node count and axis order are left exactly as the reader
    // produced them: section 2.1 measures that it already applies NxSTART
    // through the MAPC/MAPR/MAPS permutation. The only record it discards is
    // ORIGIN, so that is the only correction made here.
    const bool origin_set = AnyNonzero(header.origin);
    const bool nxstart_set = AnyNonzero(header.nxstart);
    const bool apply_origin =
        origin_set && (!nxstart_set || tiebreak == OriginSource::ORIGIN_RECORD);
    if (apply_origin) {
        float node_x = 0.0f, node_y = 0.0f, node_z = 0.0f;
        if (!result.grid->ElementToSpatialCoord(0u, node_x, node_y, node_z)) {
            throw GridError("Cannot read the position of element 0 of '" +
                            path + "' to apply its ORIGIN record");
        }
        float mid_x = 0.0f, mid_y = 0.0f, mid_z = 0.0f;
        if (!result.grid->GetMid(mid_x, mid_y, mid_z)) {
            throw GridError("Cannot read the midpoint of '" + path +
                            "' to apply its ORIGIN record");
        }
        if (!result.grid->SetMid(mid_x + (header.origin[0] - node_x),
                                 mid_y + (header.origin[1] - node_y),
                                 mid_z + (header.origin[2] - node_z))) {
            throw GridError("Cannot move '" + path +
                            "' onto the origin its header declares");
        }
    }

    result.symops = ReadSymopBlock(path, header);
    // Validation by the parser the library already has, rather than a second
    // private notion of a valid symop. An empty block parses to zero operators.
    SymOp::ParseAll(result.symops);
    return result;
}

}  // namespace Maptitude
```

- [ ] **Step 6: Build and run the new tests**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure -R MapIo
```

Expected: `MapIoReadTest.PinsTheFiveFixtures`,
`MapIoReadTest.PlacesTheEmMapAtItsOriginRecord` and
`MapIoReadTest.MovesRatherThanResamplesTheEmPayload` all pass.

- [ ] **Step 7: Run the whole suite and confirm no regression**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: the same failure count as before the task (zero failures), with three
more tests registered.

- [ ] **Step 8: Commit**

```bash
git add include/maptitude/MapIO.h src/MapIO.cpp tests/cpp/test_map_io.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "feat: read CCP4/MRC maps with their ORIGIN and symmetry records"
```

---

## Task 2: Synthetic header pins, read errors, and the endianness measurement

**Risk tier:** standard — test-only, but it contains a measurement whose outcome the plan deliberately does not predict, and one branch of that outcome edits `src/MapIO.cpp`.

**Files:**
- Modify: `tests/cpp/test_map_io.cpp` (append)
- Modify: `src/MapIO.cpp` (only on branch B of Step 6)

**Interfaces:**
- Consumes: everything Task 1 produced.
- Produces: no new public symbols. On branch B, `read_map` gains a `GridError` for a big-endian file.

- [ ] **Step 1: Add the synthetic-header helper to `tests/cpp/test_map_io.cpp`**

Append to the anonymous namespace at the top of the file. `test_map.ccp4` is the
base for every variant because it is the only fixture with `NC != NX` and the
only one with a nonzero `NxSTART` — the only one that can tell the two spacing
formulas apart.

```cpp
/// Copy a fixture into a scratch file with named header words rewritten.
///
/// The variants section 2.1 measured (permuted MAPC/MAPR/MAPS, ORIGIN and
/// NxSTART in each combination) are cheap to rebuild this way, so each
/// measurement read_map depends on becomes a pin rather than a number that
/// lives only in the design document.
class HeaderVariant {
public:
    explicit HeaderVariant(const std::string& source)
        : path_(::testing::TempDir() + "/maptitude_variant_" +
                std::to_string(++counter_) + ".ccp4") {
        std::ifstream in(source, std::ios::binary);
        bytes_.assign(std::istreambuf_iterator<char>(in),
                      std::istreambuf_iterator<char>());
    }

    ~HeaderVariant() { std::remove(path_.c_str()); }

    HeaderVariant& SetInt(const std::size_t word, const std::int32_t value) {
        std::memcpy(&bytes_[(word - 1u) * 4u], &value, 4);
        return *this;
    }

    HeaderVariant& SetFloat(const std::size_t word, const float value) {
        std::memcpy(&bytes_[(word - 1u) * 4u], &value, 4);
        return *this;
    }

    /// Write the variant out and return its path.
    const std::string& Write() {
        std::ofstream out(path_, std::ios::binary);
        out.write(bytes_.data(), static_cast<std::streamsize>(bytes_.size()));
        out.close();
        return path_;
    }

    /// Splice a symmetry block in at offset 1024 and update NSYMBT to match.
    ///
    /// The payload moves rather than being overwritten, which is what the
    /// on-disk layout actually does. Truncating it instead would make
    /// OEReadGrid fail first and the malformed-symop cases below would report
    /// GridError, never reaching the parser they exist to exercise.
    HeaderVariant& SetSymopBlock(const std::string& block) {
        std::int32_t existing = 0;
        std::memcpy(&existing, &bytes_[(24 - 1) * 4], 4);
        bytes_.replace(1024u, static_cast<std::size_t>(existing), block);
        const std::int32_t updated = static_cast<std::int32_t>(block.size());
        std::memcpy(&bytes_[(24 - 1) * 4], &updated, 4);
        return *this;
    }

    /// Cut the file short, for the case where NSYMBT outruns the file.
    HeaderVariant& TruncateTo(const std::size_t size) {
        bytes_.resize(size);
        return *this;
    }

private:
    static int counter_;
    std::string path_;
    std::string bytes_;
};

int HeaderVariant::counter_ = 0;
```

Add `#include <cstdio>`, `#include <cstring>`, `#include <fstream>`,
`#include <iterator>` and `#include <cstdint>` to the file's include block.

- [ ] **Step 2: Write the header-variant pins**

```cpp
TEST(MapIoHeaderVariantTest, HonoursAPermutedAxisOrder) {
    // MAPC/MAPR/MAPS at words 17-19. All five fixtures ship (1, 2, 3), so a
    // synthetic variant is the only evidence the reader honours a permuted
    // order.
    //
    // The committed NxSTART is (-10, -10, -10) and the grid is cubic, which
    // makes a permutation the identity on node 0: measured, the permuted and
    // unpermuted files both read back at (-5, -5, -5). So the starts have to
    // be made distinct first, or this variant tests nothing.
    //
    // Measured with NxSTART (-10, -4, 6) at spacing 0.5:
    //   MAPC/MAPR/MAPS  node 0
    //   (1, 2, 3)       (-5, -2, +3)   -- unpermuted
    //   (3, 1, 2)       (-2, +3, -5)
    //   (2, 3, 1)       (+3, -5, -2)
    //   (1, 3, 2)       (-5, +3, -2)
    // The rule the numbers show: word 17 names the crystal axis the file's
    // fast axis belongs to, so NCSTART's contribution lands on that axis.
    // Pin the placement, not an inequality.
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetInt(5, -10).SetInt(6, -4).SetInt(7, 6);
    variant.SetInt(17, 3).SetInt(18, 1).SetInt(19, 2);
    const MapFile map = read_map(variant.Write());
    const GridParams gp = get_grid_params(*map.grid);

    EXPECT_NEAR(gp.x_origin, -2.0, 1e-9);
    EXPECT_NEAR(gp.y_origin, 3.0, 1e-9);
    EXPECT_NEAR(gp.z_origin, -5.0, 1e-9);

    // The fixture is cubic, so dims and spacing are unchanged by the
    // permutation and cannot testify either way -- assert them as the
    // invariants they are, not as evidence of the permutation.
    EXPECT_EQ(map.grid->GetXDim(), 21u);
    EXPECT_NEAR(gp.x_spacing, 0.5, 1e-9);
}

TEST(MapIoHeaderVariantTest, DistinctStartsAreWhatMakeThePermutationVisible) {
    // The premise of the test above, pinned so a later change to the fixture
    // cannot silently turn it into a tautology. On the committed equal starts
    // the permutation is unobservable in node 0; the test above is only
    // meaningful because it sets distinct ones.
    HeaderVariant permuted(DataPath("test_map.ccp4"));
    permuted.SetInt(17, 3).SetInt(18, 1).SetInt(19, 2);
    const GridParams permuted_gp =
        get_grid_params(*read_map(permuted.Write()).grid);
    const GridParams plain_gp =
        get_grid_params(*read_map(DataPath("test_map.ccp4")).grid);

    EXPECT_EQ(permuted_gp.x_origin, plain_gp.x_origin);
    EXPECT_EQ(permuted_gp.y_origin, plain_gp.y_origin);
    EXPECT_EQ(permuted_gp.z_origin, plain_gp.z_origin);
}

TEST(MapIoHeaderVariantTest, OriginRecordWinsWhenNxStartIsAlsoSet) {
    // test_map.ccp4 already carries NxSTART (-10, -10, -10), which the reader
    // applies as node 0 = (-5, -5, -5). Adding a nonzero ORIGIN makes both
    // records live, which is exactly the tiebreak case.
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetFloat(50, 7.0f).SetFloat(51, 8.0f).SetFloat(52, 9.0f);
    const std::string path = variant.Write();

    const MapFile by_origin = read_map(path, OriginSource::ORIGIN_RECORD);
    const GridParams origin_gp = get_grid_params(*by_origin.grid);
    EXPECT_NEAR(origin_gp.x_origin, 7.0, 1e-6);
    EXPECT_NEAR(origin_gp.y_origin, 8.0, 1e-6);
    EXPECT_NEAR(origin_gp.z_origin, 9.0, 1e-6);

    const MapFile by_nxstart = read_map(path, OriginSource::NXSTART);
    const GridParams nxstart_gp = get_grid_params(*by_nxstart.grid);
    EXPECT_NEAR(nxstart_gp.x_origin, -5.0, 1e-6);
    EXPECT_NEAR(nxstart_gp.y_origin, -5.0, 1e-6);
    EXPECT_NEAR(nxstart_gp.z_origin, -5.0, 1e-6);
}

TEST(MapIoHeaderVariantTest, TiebreakIsIgnoredWhenOnlyOneRecordIsSet) {
    // NxSTART alone: both tiebreaks leave the reader's placement alone.
    const MapFile a = read_map(DataPath("test_map.ccp4"),
                               OriginSource::ORIGIN_RECORD);
    const MapFile b = read_map(DataPath("test_map.ccp4"),
                               OriginSource::NXSTART);
    EXPECT_NEAR(get_grid_params(*a.grid).x_origin,
                get_grid_params(*b.grid).x_origin, 1e-9);
    EXPECT_NEAR(get_grid_params(*a.grid).x_origin, -5.0, 1e-6);

    // ORIGIN alone: both tiebreaks apply it.
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetInt(5, 0).SetInt(6, 0).SetInt(7, 0);
    variant.SetFloat(50, 3.5f).SetFloat(51, 3.5f).SetFloat(52, 3.5f);
    const std::string path = variant.Write();
    EXPECT_NEAR(get_grid_params(*read_map(path, OriginSource::NXSTART).grid)
                    .x_origin,
                3.5, 1e-6);
    EXPECT_NEAR(
        get_grid_params(*read_map(path, OriginSource::ORIGIN_RECORD).grid)
            .x_origin,
        3.5, 1e-6);
}

TEST(MapIoHeaderVariantTest, ResolvesLittleEndianForEveryShippedFixture) {
    // Every committed fixture reads correctly on this little-endian host, so
    // none of them can be carrying a big-endian MACHST. Pinning that keeps a
    // future fixture from silently taking the swap path.
    const char* fixtures[] = {"1d26_2fofc.ccp4", "340d_2fofc.ccp4",
                              "3q9g_2fofc.ccp4", "390_emd_30342_A_z4.mrc"};
    for (const char* name : fixtures) {
        SCOPED_TRACE(name);
        std::ifstream in(AssetPath(name), std::ios::binary);
        char header[1024] = {0};
        in.read(header, 1024);
        EXPECT_NE(static_cast<unsigned char>(header[(54 - 1) * 4]), 0x11u);
    }
}
```

- [ ] **Step 3: Write the read error cases**

```cpp
TEST(MapIoErrorTest, RaisesOnAMissingFile) {
    EXPECT_THROW(read_map(DataPath("no_such_map.ccp4")), GridError);
}

TEST(MapIoErrorTest, RaisesOnATruncatedFile) {
    const std::string path =
        ::testing::TempDir() + "/maptitude_truncated.ccp4";
    {
        std::ofstream out(path, std::ios::binary);
        out << "not a map";
    }
    EXPECT_THROW(read_map(path), GridError);
    std::remove(path.c_str());
}

TEST(MapIoErrorTest, RaisesWhenNsymbtIsNotAMultipleOfEighty) {
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetInt(24, 37);
    EXPECT_THROW(read_map(variant.Write()), GridError);
}

TEST(MapIoErrorTest, RaisesWhenNsymbtIsNegative) {
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetInt(24, -80);
    EXPECT_THROW(read_map(variant.Write()), GridError);
}

TEST(MapIoErrorTest, RaisesWhenTheFileEndsBeforeTheSymopBlockDoes) {
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetInt(24, 160).TruncateTo(1024u + 80u);
    EXPECT_THROW(read_map(variant.Write()), GridError);
}

TEST(MapIoErrorTest, RaisesSymOpErrorOnEachMalformedRecordShape) {
    // One record per malformed shape section 2.1 measured. Each is padded to
    // the fixed 80 bytes the on-disk block uses. A valid first record precedes
    // the bad one so the case shows the parser rejecting a record rather than
    // rejecting the block wholesale.
    const char* malformed[] = {
        "not a symop at all",  // non-triplet
        "x,y",                 // two components
        "x,y,z,w",             // four components
        "x,y,q*z",             // bad coefficient
    };
    for (const char* record : malformed) {
        SCOPED_TRACE(record);
        std::string block("x,y,z");
        block.resize(80, ' ');
        std::string second(record);
        second.resize(80, ' ');
        block += second;

        HeaderVariant variant(DataPath("test_map.ccp4"));
        variant.SetSymopBlock(block);
        EXPECT_THROW(read_map(variant.Write()), SymOpError);
    }
}

TEST(MapIoErrorTest, AnEmptySymopBlockYieldsNoOperators) {
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetSymopBlock(std::string(80, ' '));
    const MapFile map = read_map(variant.Write());
    EXPECT_TRUE(map.symops.empty());
    EXPECT_TRUE(SymOp::ParseAll(map.symops).empty());
}

TEST(MapIoErrorTest, ReadsAWellFormedSymopBlockSplicedIntoAFixtureThatHadNone) {
    // The positive control for SetSymopBlock. Without it, a splice that
    // corrupted the file would make every malformed case above pass for the
    // wrong reason -- they only assert that something was rejected.
    std::string block("x,y,z");
    block.resize(80, ' ');
    std::string second("-x,-y,z+1/2");
    second.resize(80, ' ');
    block += second;

    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetSymopBlock(block);
    const MapFile map = read_map(variant.Write());
    EXPECT_EQ(map.symops, "x,y,z\n-x,-y,z+1/2");
    EXPECT_EQ(SymOp::ParseAll(map.symops).size(), 2u);
    // The payload moved rather than being overwritten, so the grid still reads.
    EXPECT_EQ(map.grid->GetSize(), 9261u);
}
```

- [ ] **Step 4: Build and run the new tests**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure -R MapIo
```

Expected: all pass. Check
`ReadsAWellFormedSymopBlockSplicedIntoAFixtureThatHadNone` first — it is the
positive control for the splice, and if it fails the four malformed cases are
passing because the file is broken rather than because the parser rejected a
record.

- [ ] **Step 5: Run the endianness measurement**

This is the one open question §9 leaves to implementation, and the plan
deliberately does not predict its answer. Write the probe first, run it, then
pick the branch its output selects.

Add to the anonymous namespace in `tests/cpp/test_map_io.cpp`:

```cpp
/// Build a big-endian copy of a little-endian CCP4 file.
///
/// Words 1-52 and 55-56 are numeric and swap; word 53 is the "MAP " string and
/// words 57-256 are the ten 80-character labels, both text, so neither does.
/// Word 54 is MACHST, which is set to the big-endian stamp rather than swapped.
/// The symmetry block is text. The payload is float32 and swaps.
std::string MakeBigEndianCopy(const std::string& source) {
    std::ifstream in(source, std::ios::binary);
    std::string bytes((std::istreambuf_iterator<char>(in)),
                      std::istreambuf_iterator<char>());

    auto swap_word = [&bytes](const std::size_t word) {
        std::uint32_t value = 0u;
        std::memcpy(&value, &bytes[(word - 1u) * 4u], 4);
        value = ((value & 0x000000FFu) << 24) | ((value & 0x0000FF00u) << 8) |
                ((value & 0x00FF0000u) >> 8) | ((value & 0xFF000000u) >> 24);
        std::memcpy(&bytes[(word - 1u) * 4u], &value, 4);
    };

    std::int32_t nsymbt = 0;
    std::memcpy(&nsymbt, &bytes[(24 - 1) * 4], 4);

    for (std::size_t word = 1; word <= 52; ++word) {
        swap_word(word);
    }
    for (std::size_t word = 55; word <= 56; ++word) {
        swap_word(word);
    }
    bytes[(54 - 1) * 4 + 0] = static_cast<char>(0x11);
    bytes[(54 - 1) * 4 + 1] = static_cast<char>(0x11);
    bytes[(54 - 1) * 4 + 2] = static_cast<char>(0x00);
    bytes[(54 - 1) * 4 + 3] = static_cast<char>(0x00);

    const std::size_t payload_start = 1024u + static_cast<std::size_t>(nsymbt);
    for (std::size_t offset = payload_start; offset + 4u <= bytes.size();
         offset += 4u) {
        std::uint32_t value = 0u;
        std::memcpy(&value, &bytes[offset], 4);
        value = ((value & 0x000000FFu) << 24) | ((value & 0x0000FF00u) << 8) |
                ((value & 0x00FF0000u) >> 8) | ((value & 0xFF000000u) >> 24);
        std::memcpy(&bytes[offset], &value, 4);
    }

    const std::string path =
        ::testing::TempDir() + "/maptitude_bigendian_1d26.ccp4";
    std::ofstream out(path, std::ios::binary);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    return path;
}
```

Then add this probe, run it, and read its output:

```cpp
TEST(MapIoEndiannessProbe, WhatOeReadGridDoesWithABigEndianFile) {
    const std::string path = MakeBigEndianCopy(AssetPath("1d26_2fofc.ccp4"));
    OESystem::OESkewGrid grid;
    const bool ok = OESystem::OEReadGrid(path, grid);
    std::cerr << "OEReadGrid returned " << (ok ? "true" : "false") << "\n";
    if (ok) {
        const GridParams gp = get_grid_params(grid);
        std::cerr << "  dim " << grid.GetXDim() << "x" << grid.GetYDim() << "x"
                  << grid.GetZDim() << "\n"
                  << "  spacing " << gp.x_spacing << ", " << gp.y_spacing
                  << ", " << gp.z_spacing << "\n"
                  << "  node 0 " << gp.x_origin << ", " << gp.y_origin << ", "
                  << gp.z_origin << "\n";
    }
    std::remove(path.c_str());
    SUCCEED();
}
```

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure -R MapIoEndiannessProbe
```

Compare against the little-endian pins for `1d26` in Task 1: dim
(49, 49, 25), spacing (0.902083, 0.902083, 1.021667), node 0 (0, 0, 0).

- [ ] **Step 6: Pin the measured outcome, and delete the probe**

Exactly one of these two branches applies. Record which one, and the probe
output that selected it, in the task report.

**Branch A — `OEReadGrid` returned `true` and reproduced the little-endian
dim, spacing and node 0.** OpenEye handles the byte order itself. `read_map`'s
MACHST-driven swap (already in `src/MapIO.cpp` from Task 1) covers the header
words `read_map` reads for itself. No source change. Replace the probe with:

```cpp
TEST(MapIoEndiannessTest, ReadsABigEndianFileAsItsLittleEndianOriginal) {
    const std::string path = MakeBigEndianCopy(AssetPath("1d26_2fofc.ccp4"));
    const MapFile big = read_map(path);
    const MapFile little = read_map(AssetPath("1d26_2fofc.ccp4"));

    EXPECT_EQ(big.grid->GetXDim(), little.grid->GetXDim());
    EXPECT_EQ(big.grid->GetYDim(), little.grid->GetYDim());
    EXPECT_EQ(big.grid->GetZDim(), little.grid->GetZDim());

    const GridParams big_gp = get_grid_params(*big.grid);
    const GridParams little_gp = get_grid_params(*little.grid);
    EXPECT_NEAR(big_gp.x_spacing, little_gp.x_spacing, 1e-6);
    EXPECT_NEAR(big_gp.y_spacing, little_gp.y_spacing, 1e-6);
    EXPECT_NEAR(big_gp.z_spacing, little_gp.z_spacing, 1e-6);
    EXPECT_NEAR(big_gp.x_origin, little_gp.x_origin, 1e-6);
    EXPECT_NEAR(big_gp.y_origin, little_gp.y_origin, 1e-6);
    EXPECT_NEAR(big_gp.z_origin, little_gp.z_origin, 1e-6);

    EXPECT_EQ(big.symops, little.symops);
    std::remove(path.c_str());
}
```

**Branch B — `OEReadGrid` returned `false`, or returned `true` with a dim,
spacing or node 0 that does not match the little-endian original.** A
big-endian file is not usable through this path. Make the refusal explicit
rather than leaving it to whichever of the two causes fired: in
`src/MapIO.cpp`'s `read_map`, immediately after `ReadRawHeader` and
`ParseHeader`, add

```cpp
    if (header.byte_swapped) {
        throw GridError(
            "Map file '" + path +
            "' declares a byte order this build cannot read (MACHST 0x11); "
            "convert it to native byte order first");
    }
```

and move the `ReadRawHeader`/`ParseHeader` pair above the `OEReadGrid` call so
the refusal precedes it — a file OpenEye reads as garbage must not reach the
caller as a grid. Replace the probe with:

```cpp
TEST(MapIoEndiannessTest, RefusesABigEndianFile) {
    const std::string path = MakeBigEndianCopy(AssetPath("1d26_2fofc.ccp4"));
    EXPECT_THROW(read_map(path), GridError);
    std::remove(path.c_str());
}
```

- [ ] **Step 7: Run the whole C++ suite**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: zero failures.

- [ ] **Step 8: Commit**

```bash
git add tests/cpp/test_map_io.cpp src/MapIO.cpp
git commit -m "test: pin header variants, read errors and big-endian handling"
```

---

## Task 3: Expose `read_map` through SWIG

**Risk tier:** standard — a hand-written out-typemap that transfers ownership of a heap grid across the language boundary, plus the tracked generated proxy.

**Files:**
- Modify: `swig/maptitude.i` (`%{ %}` include block at :5-27; enum block at :656-661; declarations area near :991; `_cpp_*` alias block at :1108-1118; wrapper area near :1444)
- Modify: `python/maptitude/maptitude.py` (regenerated build output, staged with the `.i` change)
- Modify: `python/maptitude/__init__.py` (import block at :568-637, shim classes at :641-661, `__all__` at :663)
- Create: `tests/python/test_map_io.py`

**Interfaces:**
- Consumes: `Maptitude::read_map`, `Maptitude::MapFile`, `Maptitude::OriginSource` from Task 1; the existing `_maptitude_wrap_as_oe_skew_grid` helper at `swig/maptitude.i:292`, which takes ownership of the `OESkewGrid*` it is given and deletes it.
- Produces:
  - Python `maptitude.read_map(path, tiebreak=OriginSource.ORIGIN_RECORD) -> MapFile`
  - Python `maptitude.MapFile`, a 2-tuple subclass with `.grid` and `.symops`
  - Python `maptitude.OriginSource.ORIGIN_RECORD` / `.NXSTART`, and the flat
    `OriginSource_ORIGIN_RECORD` / `OriginSource_NXSTART` SWIG constants

- [ ] **Step 1: Write the failing Python test `tests/python/test_map_io.py`**

```python
"""Python-side tests for the CCP4/MRC map I/O bindings.

The C++ tests pin the values; these check that the SWIG boundary hands them
across intact -- that the grid arrives as a native ``openeye.oegrid.OESkewGrid``
rather than a wrapper, that the symmetry text survives as ``str``, and that the
typed exceptions still land as their Python classes.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from openeye import oegrid

import maptitude
from maptitude import (
    GridError,
    MapFile,
    OriginSource,
    SymOpError,
    get_grid_params,
    get_unit_cell,
    parse_symops,
    read_map,
)

_ASSET_DIR = Path(__file__).resolve().parents[1] / "assets" / "mapq"
_DATA_DIR = Path(__file__).resolve().parents[1] / "data"


def test_read_map_returns_a_native_grid_and_symop_text():
    result = read_map(_ASSET_DIR / "1d26_2fofc.ccp4")

    assert isinstance(result, MapFile)
    assert isinstance(result.grid, oegrid.OESkewGrid)
    assert isinstance(result.symops, str)

    assert (result.grid.GetXDim(), result.grid.GetYDim(),
            result.grid.GetZDim()) == (49, 49, 25)
    assert result.grid.GetSpaceGroup() == 96
    assert len(parse_symops(result.symops)) == 8
    assert result.symops.splitlines()[0] == "x,y,z"


def test_map_file_unpacks_as_a_pair():
    grid, symops = read_map(_ASSET_DIR / "340d_2fofc.ccp4")
    assert grid.GetXDim() == 61
    assert len(parse_symops(symops)) == 8


def test_read_map_accepts_a_string_path():
    result = read_map(str(_DATA_DIR / "test_map.ccp4"))
    assert result.grid.GetXDim() == 21
    assert result.symops == ""


def test_read_map_places_the_em_map_at_its_origin_record():
    result = read_map(_ASSET_DIR / "390_emd_30342_A_z4.mrc")
    params = get_grid_params(result.grid)
    assert params.x_origin == pytest.approx(145.825, abs=1e-3)
    assert params.y_origin == pytest.approx(112.825, abs=1e-3)
    assert params.z_origin == pytest.approx(120.517, abs=1e-3)


def test_read_map_carries_the_unit_cell_on_the_grid():
    cell = get_unit_cell(read_map(_ASSET_DIR / "3q9g_2fofc.ccp4").grid)
    assert cell.a == pytest.approx(32.867, abs=1e-3)
    assert cell.c == pytest.approx(55.413, abs=1e-3)
    assert cell.alpha == pytest.approx(90.0, abs=1e-4)


def test_tiebreak_selects_which_record_wins():
    # test_map.ccp4 carries NxSTART only, so both tiebreaks agree on it.
    by_origin = read_map(_DATA_DIR / "test_map.ccp4",
                         OriginSource.ORIGIN_RECORD)
    by_nxstart = read_map(_DATA_DIR / "test_map.ccp4", OriginSource.NXSTART)
    assert get_grid_params(by_origin.grid).x_origin == pytest.approx(
        get_grid_params(by_nxstart.grid).x_origin)


def test_read_map_raises_grid_error_for_a_missing_file():
    with pytest.raises(GridError):
        read_map(_DATA_DIR / "no_such_map.ccp4")


def test_read_map_grid_survives_repeated_attribute_access():
    # The out-typemap releases a heap grid into a Python-owned object exactly
    # once. Reading .grid twice must not double free or hand back a corpse.
    result = read_map(_DATA_DIR / "test_map.ccp4")
    first = result.grid
    second = result.grid
    assert first.GetSize() == second.GetSize() == 9261


def test_symop_error_is_still_the_typed_exception():
    assert issubclass(SymOpError, maptitude.MaptitudeError)
```

- [ ] **Step 2: Run the test to verify it fails**

```bash
.venv/bin/python -m pytest tests/python/test_map_io.py -q
```

Expected: collection error — `ImportError: cannot import name 'MapFile' from 'maptitude'`.

- [ ] **Step 3: Add `MapIO.h` to the SWIG include block**

In `swig/maptitude.i`, inside the `%{ ... %}` block (:5-27), add alongside the
other `maptitude/*.h` includes, in the alphabetical position after
`maptitude/GridOps.h`:

```cpp
#include "maptitude/MapIO.h"
```

- [ ] **Step 4: Declare `OriginSource` next to `MapOp`**

In the `namespace Maptitude { ... }` block that opens at :654, immediately after
the `enum class MapOp { ... };` declaration that ends at :661, add:

```cpp
/// Which header record wins when both encode a nonzero origin.
enum class OriginSource {
    ORIGIN_RECORD,
    NXSTART
};
```

- [ ] **Step 5: Add the `MapFile` out-typemap and the `read_map` declaration**

`MapFile` is deliberately not declared to SWIG as a class: the existing
`%typemap(out) OESystem::OESkewGrid*` at :574-577 destroys the pointer it is
given, so a generated member getter on a pointer-holding struct would be unsafe
on a second access. A forward declaration plus `novaluewrapper` gives SWIG a
default-constructible, move-assignable value type without generating a proxy.

Insert immediately before the grid-operations declarations near :979, inside the
`namespace Maptitude` block:

```cpp
%feature("novaluewrapper") Maptitude::MapFile;

%typemap(out) Maptitude::MapFile {
    /* $1.grid is a unique_ptr; release it into the helper, which takes
       ownership and deletes the C++ grid after copy-assigning it into a
       Python-owned OESkewGrid. */
    PyObject* grid_obj = _maptitude_wrap_as_oe_skew_grid($1.grid.release());
    if (!grid_obj) SWIG_fail;
    PyObject* symops_obj = PyUnicode_FromStringAndSize(
        $1.symops.data(), (Py_ssize_t)$1.symops.size());
    if (!symops_obj) {
        Py_DECREF(grid_obj);
        SWIG_fail;
    }
    $result = PyTuple_New(2);
    if (!$result) {
        Py_DECREF(grid_obj);
        Py_DECREF(symops_obj);
        SWIG_fail;
    }
    PyTuple_SET_ITEM($result, 0, grid_obj);
    PyTuple_SET_ITEM($result, 1, symops_obj);
}
```

Then, inside `namespace Maptitude { ... }` with the other free-function
declarations (after the grid-operations block that ends at :991), add:

```cpp
struct MapFile;

MapFile read_map(const std::string& path,
                 OriginSource tiebreak = OriginSource::ORIGIN_RECORD);
```

- [ ] **Step 6: Add the Python-side wrapper**

In the `_cpp_*` alias block at :1108-1118, after
`_cpp_wrap_and_pad_grid = wrap_and_pad_grid`, add:

```python
_cpp_read_map = read_map
```

Then, in the module-level convenience-function area — immediately before the
`def wrap_and_pad_grid(...)` wrapper near :1444 — add:

```python
class MapFile(tuple):
    """The contents of a map file: its density grid and its symmetry text.

    A 2-tuple of ``(grid, symops)`` with the two members also reachable by
    name, so ``result.grid`` and ``grid, symops = read_map(path)`` both work.
    """

    __slots__ = ()

    def __new__(cls, grid, symops):
        return tuple.__new__(cls, (grid, symops))

    @property
    def grid(self):
        """The density carrier, an ``OESkewGrid`` at the file's origin."""
        return self[0]

    @property
    def symops(self):
        """Newline-separated triplets; ``""`` when the file carries none."""
        return self[1]

    def __repr__(self):
        return "MapFile(grid={0!r}, symops={1!r})".format(self[0], self[1])


def read_map(path, tiebreak=OriginSource_ORIGIN_RECORD):
    """Read a CCP4 or MRC map, preserving the records OEReadGrid discards.

    OEReadGrid returns the payload, the cell and the space group but never
    consults the MRC2000 ORIGIN record and does not expose the symmetry block.
    This reads both and returns a grid already moved onto the file's origin.

    :param path: Map file to read. Accepts anything ``str()`` renders as a path.
    :param tiebreak: Which record wins when ORIGIN and NxSTART both encode a
        nonzero, differing origin. One of ``OriginSource.ORIGIN_RECORD`` (the
        default) or ``OriginSource.NXSTART``. Ignored when at most one is
        nonzero.
    :returns: A :class:`MapFile` of ``(grid, symops)``.
    :raises GridError: If the file cannot be read or its header cannot be
        parsed.
    :raises SymOpError: If the symmetry block is present and does not parse.

    Example::

        result = read_map("2fofc.ccp4")
        symops = parse_symops(result.symops) if result.symops else None
    """
    grid, symops = _cpp_read_map(str(path), tiebreak)
    return MapFile(grid, symops)
```

- [ ] **Step 7: Re-export from the package**

In `python/maptitude/__init__.py`, add to the `from .maptitude import (...)`
block: `MapFile` and `read_map` under the `# Convenience functions` comment, and
`OriginSource_ORIGIN_RECORD`, `OriginSource_NXSTART` immediately after the
`MapOp_MAX` line.

Add the shim class after the `MapOp` class at :641-646, matching its shape:

```python
class OriginSource:
    """Which header record places a map when both encode a nonzero origin."""
    ORIGIN_RECORD = OriginSource_ORIGIN_RECORD
    NXSTART = OriginSource_NXSTART
```

Add to `__all__`: `"OriginSource"` after `"MapOp"`, and `"MapFile"` plus
`"read_map"` under the `# Convenience functions` comment.

- [ ] **Step 8: Rebuild, refresh the extension, and run both suites**

```bash
cmake --build build-debug -j
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
.venv/bin/python -m pytest tests/python/test_map_io.py -q
```

Expected: all nine tests in the file pass. Nine is the count Step 1 writes; a
different total means a case was dropped or duplicated in transcription.

Then restore the SWIG 4.5.0 proxy that `rebuild()` overwrote, and check it:

```bash
touch swig/maptitude.i
cmake --build build-debug -j
/usr/bin/sed -n '2p' python/maptitude/maptitude.py
```

Expected: `# Version 4.5.0`.

- [ ] **Step 9: Run the whole Python suite and the C++ suite**

```bash
.venv/bin/python -m pytest tests/python -q
ctest --test-dir build-debug --output-on-failure
```

Expected: zero failures in both.

- [ ] **Step 10: Commit**

```bash
git add swig/maptitude.i python/maptitude/maptitude.py python/maptitude/__init__.py tests/python/test_map_io.py
git commit -m "feat: expose read_map through the Python bindings"
```

---

## Task 4: The write path

**Risk tier:** high — it writes to the caller's filesystem and can destroy a pre-existing valid map if the verify/rename ordering is wrong; and §2.4 measures that an unguarded `OEWriteGrid` on an unrecognized extension aborts the process, so a missing extension check does not fail a test, it kills the test binary.

**Files:**
- Modify: `include/maptitude/MapIO.h` (append `MAP_VERIFY_TOL`, `compare_written_map`, `write_map`)
- Modify: `src/MapIO.cpp` (append the write path)
- Modify: `tests/cpp/test_map_io.cpp` (append write tests)

**Interfaces:**
- Consumes: `Maptitude::read_map` and the header helpers from Task 1; `OESystem::OEIsWriteableGrid(const std::string&)` and `OESystem::OEWriteGrid(const std::string&, const OESystem::OESkewGrid&)` from `oegrid/api/oegrid/grid_functions.h:38` and `:45`; `Maptitude::get_grid_params`, `Maptitude::get_unit_cell`.
- Produces:
  - `constexpr double Maptitude::MAP_VERIFY_TOL = 1e-6;`
  - `std::string Maptitude::compare_written_map(const OESystem::OESkewGrid& expected, const OESystem::OESkewGrid& actual);` — empty when they agree, otherwise a sentence naming the first quantity that differed.
  - `void Maptitude::write_map(const std::string& path, const OESystem::OESkewGrid& grid, const std::string& symops = "");`

- [ ] **Step 1: Extend `include/maptitude/MapIO.h`**

Append inside `namespace Maptitude`, after `read_map`:

```cpp
/// Relative tolerance for the geometry comparison write_map verifies with.
///
/// The ORIGIN record is float32, so a node-0 position that is not exactly
/// representable comes back quantized. Section 2.4 measures the worst residual
/// over five placements at 1.34e-7 relative, which this clears by a factor of
/// about seven. An exact comparison here would refuse grids this path writes
/// correctly.
constexpr double MAP_VERIFY_TOL = 1e-6;

/**
 * @brief Compare a re-read map against the grid it was written from.
 *
 * The predicate behind write_map's verification step, exposed so a test can
 * drive it directly with two deliberately different grids rather than having to
 * manufacture a file that fails on each quantity.
 *
 * Node counts and voxel values compare exactly; cell parameters, per-axis
 * spacing and the position of node 0 compare relatively at MAP_VERIFY_TOL.
 *
 * @param expected The grid handed to write_map.
 * @param actual The grid read back from the written file.
 * @return An empty string when the two agree, otherwise a sentence naming the
 *         first quantity that differed and both of its values.
 */
std::string compare_written_map(const OESystem::OESkewGrid& expected,
                                const OESystem::OESkewGrid& actual);

/**
 * @brief Write a grid as CCP4/MRC, restoring the records OEWriteGrid drops.
 *
 * Writes and verifies a temporary file, then renames it onto @p path. A grid
 * this function cannot write faithfully raises with @p path untouched, rather
 * than leaving a silently wrong map on disk or destroying a good one.
 *
 * @param path Destination. The format follows the extension, as OpenEye
 *        dispatches on it; an extension OpenEye does not recognize is
 *        rejected before anything is written.
 * @param grid Grid to write.
 * @param symops Symmetry text in the form read_map returns: one triplet per
 *        line, newline-separated. Empty writes no block.
 * @throws GridError if @p path's extension is not a grid format OpenEye
 *         writes, if the write fails, if the re-read map differs from the
 *         grid in dimensions, cell, per-axis spacing, node 0, or any voxel, or
 *         if the temporary file cannot be renamed onto @p path.
 * @throws SymOpError if symops is non-empty and does not parse.
 */
void write_map(const std::string& path,
               const OESystem::OESkewGrid& grid,
               const std::string& symops = "");
```

- [ ] **Step 2: Write the failing write tests**

Append to `tests/cpp/test_map_io.cpp`. Add these helpers to the anonymous
namespace first:

```cpp
/// A scratch destination that removes itself, so a failing assertion cannot
/// leave a stale map behind for the next run to read.
class ScratchPath {
public:
    explicit ScratchPath(const std::string& extension)
        : path_(::testing::TempDir() + "/maptitude_write_" +
                std::to_string(++counter_) + extension) {
        std::remove(path_.c_str());
    }
    ~ScratchPath() { std::remove(path_.c_str()); }
    const std::string& Str() const { return path_; }

private:
    static int counter_;
    std::string path_;
};

int ScratchPath::counter_ = 0;

/// Assert that a written file reads back as the grid it came from.
void ExpectRoundTrip(const OESystem::OESkewGrid& original,
                     const std::string& path,
                     const std::string& symops) {
    const MapFile back = read_map(path);
    ASSERT_TRUE(back.grid);
    EXPECT_EQ(compare_written_map(original, *back.grid), "");
    EXPECT_EQ(back.symops, symops);
}

/// Read @p count bytes of @p path starting at @p offset.
///
/// The symmetry-block test has to read the file as bytes. read_map strips and
/// rejoins the records, so comparing through it passes on a block whose NSYMBT
/// or record width is wrong but which strips to the same triplets, and those
/// bytes are what a consumer that is not read_map will read.
std::string ReadBytesAt(const std::string& path, const std::size_t offset,
                        const std::size_t count) {
    std::ifstream in(path, std::ios::binary);
    EXPECT_TRUE(in.good()) << "cannot open " << path;
    in.seekg(static_cast<std::streamoff>(offset));
    std::string bytes(count, '\0');
    in.read(&bytes[0], static_cast<std::streamsize>(count));
    EXPECT_EQ(in.gcount(), static_cast<std::streamsize>(count))
        << path << " holds fewer than " << (offset + count) << " bytes";
    return bytes;
}
```

Then the cases:

```cpp
TEST(MapIoWriteTest, RoundTripsEachOfTheFiveFixtures) {
    const char* fixtures[] = {"1d26_2fofc.ccp4", "340d_2fofc.ccp4",
                              "3q9g_2fofc.ccp4", "390_emd_30342_A_z4.mrc"};
    for (const char* name : fixtures) {
        SCOPED_TRACE(name);
        const MapFile source = read_map(AssetPath(name));
        ScratchPath out(".ccp4");
        write_map(out.Str(), *source.grid, source.symops);
        ExpectRoundTrip(*source.grid, out.Str(), source.symops);
    }

    SCOPED_TRACE("test_map.ccp4");
    const MapFile source = read_map(DataPath("test_map.ccp4"));
    ScratchPath out(".ccp4");
    write_map(out.Str(), *source.grid, source.symops);
    ExpectRoundTrip(*source.grid, out.Str(), source.symops);
}

TEST(MapIoWriteTest, WritesTheEmOriginIntoTheHeader) {
    // The one fixture whose node 0 exercises the ORIGIN patch at all.
    const MapFile source = read_map(AssetPath("390_emd_30342_A_z4.mrc"));
    ScratchPath out(".mrc");
    write_map(out.Str(), *source.grid, source.symops);

    std::ifstream in(out.Str(), std::ios::binary);
    char header[1024] = {0};
    in.read(header, 1024);
    float origin[3] = {0.0f, 0.0f, 0.0f};
    std::memcpy(origin, header + (50 - 1) * 4, 12);
    EXPECT_NEAR(origin[0], 145.825f, 1e-3f);
    EXPECT_NEAR(origin[1], 112.825f, 1e-3f);
    EXPECT_NEAR(origin[2], 120.517f, 1e-3f);
}

TEST(MapIoWriteTest, WritesTheSymmetryBlockAsFixedWidthRecordsOnDisk) {
    // The byte-level companion to RoundTripsEachOfTheFiveFixtures, and the test
    // side of write_map's raw symop check. The round-trip test compares
    // back.symops, which read_map has already stripped and rejoined: it passes
    // on a block whose NSYMBT is wrong, or whose records are newline-terminated
    // rather than 80-byte space-padded, because both strip to the same
    // triplets. A consumer that is not read_map reads these bytes.
    //
    // Measured on the two shipped fixtures that carry symmetry records
    // (390_emd_30342_A_z4.mrc and test_map.ccp4 both declare NSYMBT 0, so
    // neither can stand in here):
    //   1d26_2fofc.ccp4  NSYMBT  640   8 records
    //   3q9g_2fofc.ccp4  NSYMBT 1280  16 records
    // Both start "x,y,z" and end "y,x,-z", no record starts with a space, and
    // stripping each record and re-padding it to 80 with spaces reproduces the
    // on-disk block byte for byte. That last measurement is what lets this
    // demand equality with the source block rather than mere re-parsability.
    // Two fixtures, not one: a writer that hardcoded a record count would pass
    // on either alone.
    struct Fixture {
        const char* name;
        std::int32_t nsymbt;
        std::size_t records;
    };
    const Fixture fixtures[] = {{"1d26_2fofc.ccp4", 640, 8},
                                {"3q9g_2fofc.ccp4", 1280, 16}};

    for (const Fixture& fixture : fixtures) {
        SCOPED_TRACE(fixture.name);
        const std::string source_path = AssetPath(fixture.name);
        const MapFile source = read_map(source_path);
        ASSERT_FALSE(source.symops.empty())
            << "this fixture no longer carries symmetry records, so the "
               "comparisons below would hold vacuously";

        ScratchPath out(".ccp4");
        write_map(out.Str(), *source.grid, source.symops);

        const std::string header = ReadBytesAt(out.Str(), 0, 1024);
        std::int32_t nsymbt = 0;
        std::memcpy(&nsymbt, header.data() + (24 - 1) * 4, 4);
        EXPECT_EQ(nsymbt, fixture.nsymbt);

        const std::string written =
            ReadBytesAt(out.Str(), 1024, static_cast<std::size_t>(fixture.nsymbt));
        ASSERT_EQ(written.size() % 80u, 0u);
        EXPECT_EQ(written.size() / 80u, fixture.records);
        EXPECT_EQ(written.substr(0, 80),
                  std::string("x,y,z") + std::string(75, ' '));
        EXPECT_EQ(written.substr((fixture.records - 1u) * 80u, 80u),
                  std::string("y,x,-z") + std::string(74, ' '));

        // The shape assertions above name which property broke; this one is the
        // actual contract, and would otherwise fail as 640 bytes of diff.
        EXPECT_EQ(written,
                  ReadBytesAt(source_path, 1024,
                              static_cast<std::size_t>(fixture.nsymbt)));
    }
}

TEST(MapIoWriteTest, WritesToBothWritableExtensions) {
    // Both dispatch to the same CCP4 writer, so this is not a format test: it
    // is what shows the temporary carrying whichever extension it was given
    // rather than a hardcoded .ccp4.
    const MapFile source = read_map(AssetPath("1d26_2fofc.ccp4"));
    for (const char* extension : {".ccp4", ".mrc"}) {
        SCOPED_TRACE(extension);
        ScratchPath out(extension);
        write_map(out.Str(), *source.grid, source.symops);
        ExpectRoundTrip(*source.grid, out.Str(), source.symops);
    }
}

TEST(MapIoWriteTest, RoundTripsAGridWhoseNodeZeroIsAHalfIntegerOfSpacings) {
    // SetMid(0,0,0) with an even dim puts node 0 on a half integer, which
    // NCSTART cannot encode. The ORIGIN patch carries it and read_map prefers
    // ORIGIN, so the position survives. This is the regression test for the
    // integer-NCSTART refusal section 2.4 retired: if either half of that
    // mechanism regresses, this grid lands half a voxel out.
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(20u, 20u, 20u));
    ASSERT_TRUE(grid.SetUnitCell(20.0f, 20.0f, 20.0f, 90.0f, 90.0f, 90.0f,
                                 40u, 40u, 40u));
    ASSERT_TRUE(grid.SetMid(0.0f, 0.0f, 0.0f));
    ASSERT_TRUE(grid.SetSpaceGroup(1u));
    std::vector<float> values(grid.GetSize());
    for (std::size_t i = 0; i < values.size(); ++i) {
        values[i] = static_cast<float>(i % 17u);
    }
    ASSERT_TRUE(grid.SetValues(values.data(),
                               static_cast<unsigned int>(values.size())));

    const GridParams before = get_grid_params(grid);
    ASSERT_NEAR(std::fmod(std::fabs(before.x_origin / before.x_spacing), 1.0),
                0.5, 1e-6)
        << "node 0 is not a half-integer number of spacings, so this test no "
           "longer exercises what it was written for";

    ScratchPath out(".ccp4");
    write_map(out.Str(), grid);
    ExpectRoundTrip(grid, out.Str(), "");
}

TEST(MapIoWriteTest, PreservesASpaceGroupTheInputCarries) {
    const MapFile source = read_map(AssetPath("3q9g_2fofc.ccp4"));
    ScratchPath out(".ccp4");
    write_map(out.Str(), *source.grid, source.symops);
    EXPECT_EQ(read_map(out.Str()).grid->GetSpaceGroup(), 98u);
}

TEST(MapIoWriteTest, DefaultsAnAbsentSpaceGroupToP1) {
    // Deliberately not identity: section 4 defaults to P1 because an unset
    // space group makes OEWriteGrid double the cell and regrid.
    const MapFile source = read_map(AssetPath("390_emd_30342_A_z4.mrc"));
    ASSERT_EQ(source.grid->GetSpaceGroup(), 0u);
    ScratchPath out(".mrc");
    write_map(out.Str(), *source.grid);
    const MapFile back = read_map(out.Str());
    EXPECT_TRUE(back.grid->HasSpaceGroup());
    EXPECT_EQ(back.grid->GetSpaceGroup(), 1u);
}

TEST(MapIoWriteTest, RefusesAGridWhoseCellEqualsItsSampledExtent) {
    // The geometric condition behind the wrap_and_pad_grid refusal, reached
    // without a molecule: no test under tests/cpp reads a molecule from the
    // assets, and this needs no new fixture plumbing to exercise the same
    // branch. MakeEmptyGrid declares cell = n * spacing with n divisions, so
    // the written NX equals the written NC and the re-read node count comes
    // back one higher per axis. The Python suite covers the same refusal
    // through wrap_and_pad_grid itself on a real asset.
    //
    // Measured on this exact construction, with the P1 default applied as
    // step 2 applies it: dim (21,21,21), cell 10.5, spacing 0.5 writes and
    // reads back as dim (22,22,22), size 9261 -> 10648. Both OEWriteGrid and
    // OEReadGrid return true; the header is self-consistent and describes a
    // different grid, which is what the verify exists to catch.
    OESystem::OESkewGrid grid = MakeEmptyGrid(5.0, 0.5);
    const GridParams gp = get_grid_params(grid);
    const UnitCellParams cell = get_unit_cell(grid);
    ASSERT_NEAR(cell.a, gp.x_dim * gp.x_spacing, 1e-6)
        << "this grid's cell is no longer its sampled extent, so it no longer "
           "reaches the branch this test exists for";

    ScratchPath out(".ccp4");
    try {
        write_map(out.Str(), grid);
        FAIL() << "expected GridError: the written header describes a 22^3 grid";
    } catch (const GridError& error) {
        EXPECT_NE(std::string(error.what()).find("dimensions differ"),
                  std::string::npos)
            << "refused by the wrong branch: " << error.what();
    }
    std::ifstream probe(out.Str(), std::ios::binary);
    EXPECT_FALSE(probe.good()) << "a refused write left a file behind";
}

TEST(MapIoWriteTest, AFailedWriteLeavesTheDestinationAlone) {
    const MapFile source = read_map(AssetPath("1d26_2fofc.ccp4"));
    ScratchPath out(".ccp4");
    write_map(out.Str(), *source.grid, source.symops);
    const MapFile before = read_map(out.Str());

    OESystem::OESkewGrid doomed = MakeEmptyGrid(5.0, 0.5);
    EXPECT_THROW(write_map(out.Str(), doomed), GridError);

    const MapFile after = read_map(out.Str());
    EXPECT_EQ(compare_written_map(*before.grid, *after.grid), "");
    EXPECT_EQ(after.symops, before.symops);
}

TEST(MapIoWriteTest, RoundTripsAPermutedAxisOrder) {
    // Section 9 leaves the write side of MAPC/MAPR/MAPS unmeasured: no measured
    // input makes OEWriteGrid emit a permuted header, and section 4 leaves
    // NC/NX/MAPC as OEWriteGrid wrote them. Reading a permuted file and writing
    // it back is the cheapest thing that exercises the ORIGIN patch against a
    // permuted input.
    //
    // If this fails, do not patch MAPC to make it pass -- that is the axis
    // recomputation section 3.1 forbids. Record the gap in the task report,
    // change the case to EXPECT_THROW(GridError) documenting the refusal, and
    // say so. A silently wrong permuted write is the outcome to avoid; a
    // refused one is acceptable.
    HeaderVariant variant(DataPath("test_map.ccp4"));
    variant.SetInt(17, 3).SetInt(18, 1).SetInt(19, 2);
    const MapFile source = read_map(variant.Write());

    ScratchPath out(".ccp4");
    write_map(out.Str(), *source.grid, source.symops);
    ExpectRoundTrip(*source.grid, out.Str(), source.symops);
}

TEST(MapIoWriteTest, RaisesOnAnExtensionOpenEyeDoesNotWrite) {
    // Section 2.4 measures the unguarded call to be a process abort, not a
    // false return. If the check in step 1 is missing or wrong, this test does
    // not fail -- it takes the whole binary down.
    const MapFile source = read_map(DataPath("test_map.ccp4"));
    for (const char* extension : {".dat", ""}) {
        SCOPED_TRACE(extension);
        ScratchPath out(extension);
        EXPECT_THROW(write_map(out.Str(), *source.grid), GridError);
        std::ifstream probe(out.Str(), std::ios::binary);
        EXPECT_FALSE(probe.good()) << "a refused write left a file behind";
    }
}

TEST(MapIoWriteTest, RaisesSymOpErrorBeforeTouchingTheFilesystem) {
    const MapFile source = read_map(DataPath("test_map.ccp4"));
    ScratchPath out(".ccp4");
    EXPECT_THROW(write_map(out.Str(), *source.grid, "not a symop"), SymOpError);
    std::ifstream probe(out.Str(), std::ios::binary);
    EXPECT_FALSE(probe.good());
}
```

And the verify-seam pairs, one per quantity — this is §6's "internal predicate a
C++ test calls directly with two deliberately different grids":

```cpp
namespace {

/// A small grid the seam tests mutate one quantity at a time.
OESystem::OESkewGrid SeamGrid() {
    OESystem::OESkewGrid grid;
    grid.SetDim(4u, 5u, 6u);
    grid.SetUnitCell(4.0f, 5.0f, 6.0f, 90.0f, 90.0f, 90.0f, 8u, 10u, 12u);
    grid.SetMid(0.0f, 0.0f, 0.0f);
    grid.SetSpaceGroup(1u);
    std::vector<float> values(grid.GetSize(), 1.0f);
    grid.SetValues(values.data(), static_cast<unsigned int>(values.size()));
    return grid;
}

}  // namespace

TEST(MapIoVerifySeamTest, AgreesWithItself) {
    const OESystem::OESkewGrid grid = SeamGrid();
    EXPECT_EQ(compare_written_map(grid, grid), "");
}

TEST(MapIoVerifySeamTest, NamesADimensionDifference) {
    const OESystem::OESkewGrid expected = SeamGrid();
    OESystem::OESkewGrid actual = SeamGrid();
    ASSERT_TRUE(actual.SetDim(4u, 5u, 7u));
    const std::string message = compare_written_map(expected, actual);
    EXPECT_NE(message.find("dimension"), std::string::npos) << message;
}

TEST(MapIoVerifySeamTest, NamesACellDifference) {
    const OESystem::OESkewGrid expected = SeamGrid();
    OESystem::OESkewGrid actual = SeamGrid();
    ASSERT_TRUE(actual.SetUnitCell(4.5f, 5.0f, 6.0f, 90.0f, 90.0f, 90.0f,
                                   8u, 10u, 12u));
    const std::string message = compare_written_map(expected, actual);
    EXPECT_NE(message.find("cell"), std::string::npos) << message;
}

TEST(MapIoVerifySeamTest, NamesASpacingDifference) {
    // Same dim and same declared cell edges, different division count -- so
    // the spacing moves while dim and cell do not. A verify that skipped
    // spacing would pass this pair.
    const OESystem::OESkewGrid expected = SeamGrid();
    OESystem::OESkewGrid actual = SeamGrid();
    ASSERT_TRUE(actual.SetUnitCell(4.0f, 5.0f, 6.0f, 90.0f, 90.0f, 90.0f,
                                   16u, 20u, 24u));

    // The pair rests on SetUnitCell's division count moving the derived
    // spacing. If it stops doing that, the assertion below still passes for the
    // wrong reason, so state the premise rather than assume it.
    const GridParams expected_gp = get_grid_params(expected);
    const GridParams actual_gp = get_grid_params(actual);
    ASSERT_NE(expected_gp.x_spacing, actual_gp.x_spacing)
        << "the two grids have the same spacing, so this pair no longer "
           "discriminates a verify that skips spacing";
    ASSERT_EQ(expected_gp.x_dim, actual_gp.x_dim);

    const std::string message = compare_written_map(expected, actual);
    EXPECT_NE(message.find("spacing"), std::string::npos) << message;
}

TEST(MapIoVerifySeamTest, NamesANodeZeroDifference) {
    const OESystem::OESkewGrid expected = SeamGrid();
    OESystem::OESkewGrid actual = SeamGrid();
    ASSERT_TRUE(actual.SetMid(1.0f, 0.0f, 0.0f));
    const std::string message = compare_written_map(expected, actual);
    EXPECT_NE(message.find("node 0"), std::string::npos) << message;
}

TEST(MapIoVerifySeamTest, NamesAVoxelDifference) {
    const OESystem::OESkewGrid expected = SeamGrid();
    OESystem::OESkewGrid actual = SeamGrid();
    std::vector<float> values(actual.GetSize(), 1.0f);
    values[7] = 2.0f;
    ASSERT_TRUE(actual.SetValues(values.data(),
                                 static_cast<unsigned int>(values.size())));
    const std::string message = compare_written_map(expected, actual);
    EXPECT_NE(message.find("voxel"), std::string::npos) << message;
}
```

These cases need no new includes. `MakeEmptyGrid` comes from `fixtures.h`, which
Task 1 already included and pulled in with `using namespace MaptitudeTest;`.
Do not add `maptitude/GridOps.h` or `<oechem.h>`: nothing in this test file calls
`wrap_and_pad_grid` or builds a molecule, and the C++ suite has no
molecule-from-file loader to build one with. The faithful `wrap_and_pad_grid`
refusal is Task 5's, in Python, where the ligand loading already exists.

- [ ] **Step 3: Run to verify the build fails**

```bash
cmake --build build-debug -j
```

Expected: undefined symbols for `Maptitude::write_map` and
`Maptitude::compare_written_map`.

- [ ] **Step 4: Implement `compare_written_map` in `src/MapIO.cpp`**

Add to the anonymous namespace:

```cpp
/// True when two quantities agree to within @p tol scaled by their magnitude.
///
/// The same shape as the predicate in Grid.cpp, which lives in an anonymous
/// namespace there and so cannot be linked from this translation unit.
bool NearlyEqualRelative(const double p, const double q, const double tol) {
    const double scale = std::max(1.0, std::max(std::fabs(p), std::fabs(q)));
    return std::fabs(p - q) <= tol * scale;
}

std::string Describe(const char* label, const double expected,
                     const double actual) {
    std::ostringstream out;
    out << label << " differs: wrote " << actual << ", expected " << expected;
    return out.str();
}
```

and the public definition after `read_map`:

```cpp
std::string compare_written_map(const OESystem::OESkewGrid& expected,
                                const OESystem::OESkewGrid& actual) {
    // Node counts first: a dim mismatch makes every later comparison
    // meaningless, and it is the one the sub-box case trips.
    if (expected.GetXDim() != actual.GetXDim() ||
        expected.GetYDim() != actual.GetYDim() ||
        expected.GetZDim() != actual.GetZDim()) {
        std::ostringstream out;
        out << "dimensions differ: wrote " << actual.GetXDim() << "x"
            << actual.GetYDim() << "x" << actual.GetZDim() << ", expected "
            << expected.GetXDim() << "x" << expected.GetYDim() << "x"
            << expected.GetZDim();
        return out.str();
    }
    if (expected.GetSize() != actual.GetSize()) {
        return Describe("voxel count", expected.GetSize(), actual.GetSize());
    }

    if (expected.HasUnitCell() != actual.HasUnitCell()) {
        return std::string("unit cell presence differs: wrote ") +
               (actual.HasUnitCell() ? "one" : "none") + ", expected " +
               (expected.HasUnitCell() ? "one" : "none");
    }
    if (expected.HasUnitCell()) {
        const UnitCellParams want = get_unit_cell(expected);
        const UnitCellParams got = get_unit_cell(actual);
        const struct {
            const char* label;
            double want;
            double got;
        } cell_terms[] = {
            {"cell edge a", want.a, got.a},
            {"cell edge b", want.b, got.b},
            {"cell edge c", want.c, got.c},
            {"cell angle alpha", want.alpha, got.alpha},
            {"cell angle beta", want.beta, got.beta},
            {"cell angle gamma", want.gamma, got.gamma},
        };
        for (const auto& term : cell_terms) {
            if (!NearlyEqualRelative(term.want, term.got, MAP_VERIFY_TOL)) {
                return Describe(term.label, term.want, term.got);
            }
        }
    }

    const GridParams want_gp = get_grid_params(expected);
    const GridParams got_gp = get_grid_params(actual);
    const struct {
        const char* label;
        double want;
        double got;
    } geometry_terms[] = {
        {"spacing along x", want_gp.x_spacing, got_gp.x_spacing},
        {"spacing along y", want_gp.y_spacing, got_gp.y_spacing},
        {"spacing along z", want_gp.z_spacing, got_gp.z_spacing},
        {"node 0 x", want_gp.x_origin, got_gp.x_origin},
        {"node 0 y", want_gp.y_origin, got_gp.y_origin},
        {"node 0 z", want_gp.z_origin, got_gp.z_origin},
    };
    for (const auto& term : geometry_terms) {
        if (!NearlyEqualRelative(term.want, term.got, MAP_VERIFY_TOL)) {
            return Describe(term.label, term.want, term.got);
        }
    }

    const float* want_values = expected.GetValues();
    const float* got_values = actual.GetValues();
    for (unsigned int i = 0; i < expected.GetSize(); ++i) {
        if (want_values[i] != got_values[i]) {
            std::ostringstream out;
            out << "voxel " << i << " differs: wrote " << got_values[i]
                << ", expected " << want_values[i];
            return out.str();
        }
    }
    return std::string();
}
```

Add `#include <algorithm>`, `#include <cmath>`, `#include <filesystem>`,
`#include <ios>`, `#include <iterator>`, `#include <random>`,
`#include <system_error>` and `#include <utility>` to the file's include block.
`<iterator>` is for `std::istreambuf_iterator` in `PatchHeaderRecords` and
`<utility>` for `std::move` in `TemporaryFile`; Task 1's block has neither, and
the `<iterator>` Task 2 adds goes into `tests/cpp/test_map_io.cpp`, not here.

- [ ] **Step 5: Implement `write_map` in `src/MapIO.cpp`**

Add to the anonymous namespace:

```cpp
/// Deletes its file unless released, so every failure path between the write
/// and the rename leaves nothing behind.
class TemporaryFile {
public:
    explicit TemporaryFile(std::filesystem::path path)
        : path_(std::move(path)) {}
    ~TemporaryFile() {
        if (!released_) {
            std::error_code ignored;
            std::filesystem::remove(path_, ignored);
        }
    }
    TemporaryFile(const TemporaryFile&) = delete;
    TemporaryFile& operator=(const TemporaryFile&) = delete;

    const std::filesystem::path& Path() const { return path_; }
    void Release() { released_ = true; }

private:
    std::filesystem::path path_;
    bool released_ = false;
};

/// A hidden sibling of @p dest that keeps its extension and does not yet exist.
///
/// Same directory, so the rename stays within one filesystem where POSIX
/// rename is atomic. Same extension, because OpenEye's format dispatch reads
/// the name it is handed: a ".tmp" or ".ccp4.tmp" temporary is the case that
/// aborts the process, and the check on the caller's path would not cover it.
///
/// The existence check is a filter, not a reservation. It closes the case that
/// actually happens -- a temporary left behind by a crashed or killed run,
/// which would otherwise be silently truncated and could collide again on the
/// next call if std::random_device degrades to a deterministic sequence. It
/// does not close a TOCTOU race against a concurrent writer; nothing short of
/// an atomic create would, and mkstemps -- the obvious way to get one -- costs
/// a permissions regression. Measured on this machine under umask 0022:
/// mkstemps creates its file at mode 0600, rename carries that 0600 onto the
/// destination, and an ordinary create lands at 0644. So every map written
/// through mkstemps would come out readable only by the user who wrote it.
/// Two concurrent write_map calls to the same destination are already
/// unsafe at the rename regardless of how the temporary is named, so the
/// reservation would buy nothing the caller can rely on and would cost a
/// visible permissions regression.
std::filesystem::path MakeTemporarySibling(const std::filesystem::path& dest) {
    constexpr int MAX_ATTEMPTS = 8;
    std::random_device entropy;
    for (int attempt = 0; attempt < MAX_ATTEMPTS; ++attempt) {
        std::ostringstream name;
        name << "." << dest.stem().string() << "-" << std::hex << entropy()
             << dest.extension().string();
        std::filesystem::path candidate = dest.parent_path() / name.str();
        std::error_code ignored;
        if (!std::filesystem::exists(candidate, ignored)) {
            return candidate;
        }
    }
    throw GridError("Cannot write '" + dest.string() +
                    "': no free temporary name beside it after " +
                    std::to_string(MAX_ATTEMPTS) + " attempts");
}

/// Normalize symop text to the one-triplet-per-line form read_map returns.
std::string CanonicalSymops(const std::string& symops) {
    std::string joined;
    std::size_t start = 0;
    while (start <= symops.size() && !symops.empty()) {
        const std::size_t end = symops.find('\n', start);
        const std::string record = Strip(
            end == std::string::npos ? symops.substr(start)
                                     : symops.substr(start, end - start));
        if (!record.empty()) {
            if (!joined.empty()) {
                joined += '\n';
            }
            joined += record;
        }
        if (end == std::string::npos) {
            break;
        }
        start = end + 1;
    }
    return joined;
}

/// The fixed-width, space-padded, separator-free on-disk form.
std::string SymopBlockBytes(const std::string& canonical) {
    std::string block;
    if (canonical.empty()) {
        return block;
    }
    std::size_t start = 0;
    while (start <= canonical.size()) {
        const std::size_t end = canonical.find('\n', start);
        const std::string record =
            end == std::string::npos ? canonical.substr(start)
                                     : canonical.substr(start, end - start);
        std::string padded = record;
        padded.resize(SYMOP_RECORD_BYTES, ' ');
        block += padded;
        if (end == std::string::npos) {
            break;
        }
        start = end + 1;
    }
    return block;
}

/// Read the @p count bytes of symmetry records that follow the 1024-byte
/// header.
///
/// ReadRawHeader stops at the header, which is all the read path needs; the
/// verify step needs the block itself, so it gets its own reader rather than
/// widening that one and making every read_map call carry the extra bytes.
std::string ReadSymopBlock(const std::filesystem::path& file,
                           const std::size_t count) {
    std::string block(count, '\0');
    if (count == 0u) {
        return block;
    }
    std::ifstream in(file, std::ios::binary);
    if (!in) {
        throw GridError("Cannot reopen '" + file.string() +
                        "' to verify its symmetry block");
    }
    in.seekg(static_cast<std::streamoff>(CCP4_HEADER_BYTES));
    in.read(&block[0], static_cast<std::streamsize>(count));
    if (in.gcount() != static_cast<std::streamsize>(count)) {
        throw GridError("'" + file.string() + "' declares " +
                        std::to_string(count) +
                        " bytes of symmetry records but holds fewer");
    }
    return block;
}

/// Write one 4-byte header word, counting words from 1 as the format does.
///
/// The mirror of WordAsInt's read side, and the only thing in this file that
/// writes inside the 1024-byte header -- PatchHeaderRecords also splices the
/// symop block, but that starts past it. It takes the word already in file byte
/// order; the caller swaps.
void SetRawWord(std::string& bytes, const std::size_t word,
                const std::uint32_t raw) {
    std::memcpy(&bytes[(word - 1u) * 4u], &raw, 4);
}

/// Splice NSYMBT, the symop block and ORIGIN into a file OEWriteGrid produced.
///
/// NX/NY/NZ is deliberately not patched: section 2.4 measures the dim - 1
/// patch an earlier draft applied here as a no-op on whole-cell grids and a
/// silent corruption on a sub-box, where it preserves dim, cell and voxel
/// count while moving the spacing and the grid's position.
void PatchHeaderRecords(const std::filesystem::path& file,
                        const std::string& canonical_symops,
                        const OESystem::OESkewGrid& grid) {
    std::string bytes;
    {
        std::ifstream in(file, std::ios::binary);
        if (!in) {
            throw GridError("Cannot reopen '" + file.string() +
                            "' to restore its header records");
        }
        bytes.assign(std::istreambuf_iterator<char>(in),
                     std::istreambuf_iterator<char>());
    }
    if (bytes.size() < CCP4_HEADER_BYTES) {
        throw GridError("OEWriteGrid produced '" + file.string() +
                        "' with a header shorter than " +
                        std::to_string(CCP4_HEADER_BYTES) + " bytes");
    }

    // Match whatever byte order OEWriteGrid emitted rather than assuming one.
    const bool swapped = FileIsBigEndian(bytes) == HostIsLittleEndian();
    auto put_int = [&bytes, swapped](const std::size_t word,
                                     const std::int32_t value) {
        std::uint32_t raw = 0u;
        std::memcpy(&raw, &value, 4);
        SetRawWord(bytes, word, swapped ? Swap32(raw) : raw);
    };
    auto put_float = [&bytes, swapped](const std::size_t word,
                                       const float value) {
        std::uint32_t raw = 0u;
        std::memcpy(&raw, &value, 4);
        SetRawWord(bytes, word, swapped ? Swap32(raw) : raw);
    };

    const std::int32_t existing_nsymbt = WordAsInt(bytes, WORD_NSYMBT, swapped);
    if (existing_nsymbt < 0 ||
        static_cast<std::size_t>(existing_nsymbt) >
            bytes.size() - CCP4_HEADER_BYTES) {
        throw GridError("OEWriteGrid produced '" + file.string() +
                        "' with an unusable NSYMBT of " +
                        std::to_string(existing_nsymbt));
    }

    const std::string block = SymopBlockBytes(canonical_symops);
    bytes.replace(CCP4_HEADER_BYTES, static_cast<std::size_t>(existing_nsymbt),
                  block);
    put_int(WORD_NSYMBT, static_cast<std::int32_t>(block.size()));

    float node_x = 0.0f, node_y = 0.0f, node_z = 0.0f;
    if (!grid.ElementToSpatialCoord(0u, node_x, node_y, node_z)) {
        throw GridError("Cannot read the position of element 0 to write the "
                        "ORIGIN record of '" + file.string() + "'");
    }
    if (node_x != 0.0f || node_y != 0.0f || node_z != 0.0f) {
        put_float(WORD_ORIGIN + 0u, node_x);
        put_float(WORD_ORIGIN + 1u, node_y);
        put_float(WORD_ORIGIN + 2u, node_z);
    }

    std::ofstream out(file, std::ios::binary | std::ios::trunc);
    if (!out) {
        throw GridError("Cannot rewrite '" + file.string() +
                        "' with its restored header records");
    }
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    out.close();
    if (!out) {
        throw GridError("Failed while rewriting '" + file.string() + "'");
    }
}
```

and the public definition:

```cpp
void write_map(const std::string& path, const OESystem::OESkewGrid& grid,
               const std::string& symops) {
    // Step 1: validate both arguments before touching the filesystem, so a bad
    // call fails without leaving a partial file.
    SymOp::ParseAll(symops);
    if (!OESystem::OEIsWriteableGrid(path)) {
        // Section 2.4 measures that OEWriteGrid on an extension OpenEye does
        // not recognize prints a fatal error and exits rather than returning
        // false. This check is the only thing between the caller and a killed
        // process; once OEWriteGrid has the path there is nothing to catch.
        throw GridError("Cannot write '" + path +
                        "': OpenEye writes no grid format with this "
                        "file extension");
    }

    // Step 2: copy, and default the space group. Section 2.3 shows an unset
    // space group is what makes OEWriteGrid double the cell and regrid.
    OESystem::OESkewGrid out(grid);
    if (!out.HasSpaceGroup() && !out.SetSpaceGroup(1u)) {
        throw GridError("Cannot default the space group to P1 before "
                        "writing '" + path + "'");
    }

    const std::filesystem::path dest(path);
    TemporaryFile temporary(MakeTemporarySibling(dest));

    // Step 3.
    if (!OESystem::OEWriteGrid(temporary.Path().string(), out)) {
        throw GridError("OEWriteGrid failed while writing '" + path + "'");
    }

    // Step 4.
    const std::string canonical = CanonicalSymops(symops);
    PatchHeaderRecords(temporary.Path(), canonical, out);

    // Step 5: verify against a read_map re-read. The round trip is closed
    // under read_map, not under OEReadGrid: the bare reader never consults
    // ORIGIN, so a map written with a nonzero one lands wrong by construction.
    const MapFile back = read_map(temporary.Path().string());
    const std::string difference = compare_written_map(out, *back.grid);
    if (!difference.empty()) {
        throw GridError("Refusing to write '" + path +
                        "': the map read back from disk " + difference);
    }
    if (back.symops != canonical) {
        throw GridError("Refusing to write '" + path +
                        "': the symmetry block read back from disk does not "
                        "match the one written");
    }

    // Both remaining checks read the raw bytes, because read_map normalizes
    // away exactly what they are checking. Read the header once, and
    // unconditionally: gating it on a nonzero node 0 would gate the NSYMBT
    // check with it. The symop check below opens the file a second time for the
    // block itself, which starts past what ReadRawHeader returns.
    const std::string raw = ReadRawHeader(temporary.Path().string());
    const MapHeader written = ParseHeader(raw);

    // back.symops above compares the parsed text. This compares the bytes:
    // NSYMBT and the fixed-width record shape are what a consumer that is not
    // read_map will read, and the text comparison passes on a block whose
    // padding or record count is wrong but which strips to the same triplets.
    const std::string expected_block = SymopBlockBytes(canonical);
    if (static_cast<std::size_t>(written.nsymbt) != expected_block.size()) {
        throw GridError("Refusing to write '" + path + "': NSYMBT is " +
                        std::to_string(written.nsymbt) + " but the symmetry "
                        "block is " + std::to_string(expected_block.size()) +
                        " bytes");
    }
    if (ReadSymopBlock(temporary.Path(), expected_block.size()) !=
        expected_block) {
        throw GridError("Refusing to write '" + path +
                        "': the symmetry records on disk are not the "
                        "80-byte space-padded block that was written");
    }

    // The ORIGIN record is checked separately from the placement above,
    // because a zero ORIGIN whose NxSTART happens to place node 0 correctly
    // would pass the placement comparison while losing the record.
    float node_x = 0.0f, node_y = 0.0f, node_z = 0.0f;
    if (!out.ElementToSpatialCoord(0u, node_x, node_y, node_z)) {
        // Checked rather than ignored: on failure the three stay 0.0f, which is
        // precisely the value that skips the comparison below. PatchHeaderRecords
        // already made this call succeed on this grid, so reaching here means
        // something changed underneath us.
        throw GridError("Refusing to write '" + path +
                        "': cannot read the position of element 0 to verify "
                        "the ORIGIN record");
    }
    if (node_x != 0.0f || node_y != 0.0f || node_z != 0.0f) {
        if (!NearlyEqualRelative(node_x, written.origin[0], MAP_VERIFY_TOL) ||
            !NearlyEqualRelative(node_y, written.origin[1], MAP_VERIFY_TOL) ||
            !NearlyEqualRelative(node_z, written.origin[2], MAP_VERIFY_TOL)) {
            throw GridError("Refusing to write '" + path +
                            "': the ORIGIN record read back from disk does "
                            "not match the grid's node 0");
        }
    }

    // Step 6: the only step that modifies the destination, and it runs only
    // after step 5 has passed.
    std::error_code rename_error;
    std::filesystem::rename(temporary.Path(), dest, rename_error);
    if (rename_error) {
        throw GridError("Verified map could not be renamed onto '" + path +
                        "': " + rename_error.message());
    }
    temporary.Release();
}
```

- [ ] **Step 6: Build and run the write tests**

```bash
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure -R MapIo
```

Expected: every `MapIoWriteTest` and `MapIoVerifySeamTest` case passes.

If `RaisesOnAnExtensionOpenEyeDoesNotWrite` does not appear in the output at all
and the run reports the binary died, the extension check is being reached too
late — fix the ordering in `write_map` before anything else, since that failure
mode takes the whole suite down rather than reporting.

- [ ] **Step 7: Run the whole suite**

```bash
ctest --test-dir build-debug --output-on-failure
```

Expected: zero failures.

- [ ] **Step 8: Commit**

```bash
git add include/maptitude/MapIO.h src/MapIO.cpp tests/cpp/test_map_io.cpp
git commit -m "feat: write CCP4/MRC maps with a verified atomic round trip"
```

---

## Task 5: Expose `write_map` through SWIG

**Risk tier:** high — this is the durable-record writer's public entry point. Task 4's safety argument rests on `write_map` receiving the caller's real destination path; this task owns the `os.PathLike`-to-`str` conversion that decides which file on disk gets replaced, and a wrapper that mangles or drops a path clobbers a file the caller never named. That the C++ call is where the logic lives is exactly why the wrapper needs the gate: `write_map` validates the extension it is handed, not that the path is the one the caller meant, so a wrapper that hands it a wrong-but-writable path passes every check downstream.

**Files:**
- Modify: `swig/maptitude.i` (declarations area; `_cpp_*` alias block; wrapper area)
- Modify: `python/maptitude/maptitude.py` (regenerated build output)
- Modify: `python/maptitude/__init__.py` (import block, `__all__`)
- Modify: `tests/python/test_map_io.py` (append)

**Interfaces:**
- Consumes: `Maptitude::write_map` from Task 4; the `MapFile` Python class and `read_map` wrapper from Task 3; the existing Python exports `maptitude.fc_density`, `maptitude.wrap_and_pad_grid` and `maptitude.UnitCell` (`python/maptitude/__init__.py:623`, `:614`, and the `UnitCell` class), used only by the tests.
- Produces: Python `maptitude.write_map(path, grid, symops="") -> None`.

- [ ] **Step 1: Append the failing tests to `tests/python/test_map_io.py`**

```python
def test_write_map_round_trips_a_crystallographic_asset(tmp_path):
    source = read_map(_ASSET_DIR / "1d26_2fofc.ccp4")
    out = tmp_path / "round_trip.ccp4"

    maptitude.write_map(out, source.grid, source.symops)

    back = read_map(out)
    assert (back.grid.GetXDim(), back.grid.GetYDim(),
            back.grid.GetZDim()) == (49, 49, 25)
    assert back.grid.GetSpaceGroup() == 96
    assert back.symops == source.symops

    before = get_grid_params(source.grid)
    after = get_grid_params(back.grid)
    assert after.x_spacing == pytest.approx(before.x_spacing, rel=1e-6)
    assert after.y_spacing == pytest.approx(before.y_spacing, rel=1e-6)
    assert after.z_spacing == pytest.approx(before.z_spacing, rel=1e-6)
    assert after.x_origin == pytest.approx(before.x_origin, abs=1e-6)

    original = source.grid.GetValues()
    written = back.grid.GetValues()
    assert [written[i] for i in range(back.grid.GetSize())] == [
        original[i] for i in range(source.grid.GetSize())
    ]


def test_write_map_carries_the_em_origin(tmp_path):
    source = read_map(_ASSET_DIR / "390_emd_30342_A_z4.mrc")
    out = tmp_path / "em.mrc"

    maptitude.write_map(out, source.grid)

    after = get_grid_params(read_map(out).grid)
    assert after.x_origin == pytest.approx(145.825, abs=1e-3)
    assert after.y_origin == pytest.approx(112.825, abs=1e-3)
    assert after.z_origin == pytest.approx(120.517, abs=1e-3)


def test_write_map_accepts_both_writable_extensions(tmp_path):
    source = read_map(_DATA_DIR / "test_map.ccp4")
    for name in ("out.ccp4", "out.mrc"):
        out = tmp_path / name
        maptitude.write_map(out, source.grid)
        assert read_map(out).grid.GetSize() == 9261


def test_write_map_defaults_an_absent_space_group_to_p1(tmp_path):
    source = read_map(_ASSET_DIR / "390_emd_30342_A_z4.mrc")
    assert source.grid.GetSpaceGroup() == 0
    out = tmp_path / "p1.mrc"
    maptitude.write_map(out, source.grid)
    assert read_map(out).grid.GetSpaceGroup() == 1


def test_write_map_raises_on_an_unwritable_extension(tmp_path):
    source = read_map(_DATA_DIR / "test_map.ccp4")
    out = tmp_path / "density.dat"
    with pytest.raises(GridError):
        maptitude.write_map(out, source.grid)
    assert not out.exists()


def test_write_map_raises_on_unparseable_symops(tmp_path):
    source = read_map(_DATA_DIR / "test_map.ccp4")
    out = tmp_path / "bad_symops.ccp4"
    with pytest.raises(SymOpError):
        maptitude.write_map(out, source.grid, "not a symop")
    assert not out.exists()


# pdb, resolution, node count. The resolutions are the ones
# tests/python/test_validation.py already pins in _PDB_RESOLUTIONS:113-117; the
# node counts are what read_map returns for the observed map, which fc_density
# copies onto its output.
_FC_CASES = [
    ("1d26", 2.12, (49, 49, 25)),
    ("3q9g", 2.05, (37, 37, 61)),
    ("340d", 1.60, (61, 61, 37)),
]


@pytest.mark.parametrize(("pdb", "resolution", "dim"), _FC_CASES)
def test_write_map_round_trips_fc_density_output(pdb, resolution, dim, tmp_path):
    """Section 6's fc_density case, on all three crystallographic assets.

    Distinct from the read-fixture round trips above in what produced the
    carrier: fc_density built this grid and computed its payload, where those
    cases write back a grid read_map constructed from a header. The geometry is
    inherited from the observed map, which is what keeps it writable -- it is
    the contrast case for the sub-box refusal below, since fc_density leaves the
    observed map's cell-to-spacing ratio alone and wrap_and_pad_grid does not.
    It is also the shape a caller most wants to write: a model map they just
    computed.
    """
    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(str(_ASSET_DIR / f"{pdb}.cif"))
    assert oechem.OEReadMolecule(ifs, mol)
    ifs.close()

    source = read_map(_ASSET_DIR / f"{pdb}_2fofc.ccp4")
    cell = get_unit_cell(source.grid)
    # 90-degree angles, as test_validation.py:395 does for the same three
    # structures. DensityCalculator refuses any other angle outright
    # (src/DensityCalculator.cpp:43), so this is not a rounding convenience.
    fc = fc_density(
        mol, source.grid, resolution,
        UnitCell(cell.a, cell.b, cell.c, 90.0, 90.0, 90.0),
        symops=parse_symops(source.symops) or None,
    )

    out = tmp_path / f"{pdb}_fc.ccp4"
    maptitude.write_map(out, fc, source.symops)

    back = read_map(out)
    assert (back.grid.GetXDim(), back.grid.GetYDim(),
            back.grid.GetZDim()) == dim
    assert back.grid.GetSpaceGroup() == fc.GetSpaceGroup()
    assert back.symops == source.symops

    before = get_grid_params(fc)
    after = get_grid_params(back.grid)
    assert after.x_spacing == pytest.approx(before.x_spacing, rel=1e-6)
    assert after.y_spacing == pytest.approx(before.y_spacing, rel=1e-6)
    assert after.z_spacing == pytest.approx(before.z_spacing, rel=1e-6)
    assert after.x_origin == pytest.approx(before.x_origin, abs=1e-6)

    original = fc.GetValues()
    written = back.grid.GetValues()
    assert [written[i] for i in range(back.grid.GetSize())] == [
        original[i] for i in range(fc.GetSize())
    ]


def _padded_sub_box(source):
    """The wrap_and_pad_grid box around 1d26's ligand: the one refused shape.

    Lives in Python because the C++ suite has no molecule-from-file loader.
    Its C++ counterpart reaches the same branch with a hand-built grid, which
    reproduces the geometric condition but is not the call section 2.4 measured
    the refusal on -- so this is where that measurement is actually pinned.
    """
    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(str(_ASSET_DIR / "1d26.cif"))
    assert oechem.OEReadMolecule(ifs, mol)
    ifs.close()

    cell = get_unit_cell(source.grid)
    padded = wrap_and_pad_grid(source.grid, mol, cell.a, cell.b, cell.c)
    assert padded is not None, (
        "wrap_and_pad_grid returned None, so the ligand already fits and there "
        "is no sub-box to refuse"
    )
    return padded


def test_write_map_refuses_a_wrap_and_pad_sub_box(tmp_path):
    source = read_map(_ASSET_DIR / "1d26_2fofc.ccp4")
    out = tmp_path / "sub_box.ccp4"

    with pytest.raises(GridError) as excinfo:
        maptitude.write_map(out, _padded_sub_box(source))

    assert "dimensions differ" in str(excinfo.value)
    assert not out.exists()


def test_a_refused_write_leaves_the_destination_alone(tmp_path):
    source = read_map(_ASSET_DIR / "1d26_2fofc.ccp4")
    out = tmp_path / "existing.ccp4"
    maptitude.write_map(out, source.grid, source.symops)
    before = out.read_bytes()

    with pytest.raises(GridError):
        maptitude.write_map(out, _padded_sub_box(source))

    assert out.read_bytes() == before
```

Extend the two import blocks Task 3 wrote at the top of the file so they read:

```python
from openeye import oechem, oegrid

import maptitude
from maptitude import (
    GridError,
    MapFile,
    OriginSource,
    SymOpError,
    UnitCell,
    fc_density,
    get_grid_params,
    get_unit_cell,
    parse_symops,
    read_map,
    wrap_and_pad_grid,
)
```

Do not add `write_map` to that list. The tests above call it as
`maptitude.write_map`, which is the form Task 3's file already uses, and adding
the bare name would leave one function reachable under two names in one file.

- [ ] **Step 2: Run to verify it fails**

```bash
.venv/bin/python -m pytest tests/python/test_map_io.py -q
```

Expected: `AttributeError: module 'maptitude' has no attribute 'write_map'`.

- [ ] **Step 3: Declare `write_map` to SWIG**

In `swig/maptitude.i`, inside `namespace Maptitude { ... }`, immediately after
the `read_map` declaration Task 3 added:

```cpp
void write_map(const std::string& path,
               const OESystem::OESkewGrid& grid,
               const std::string& symops = "");
```

The `OESystem::OESkewGrid&` argument is already covered by
`OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OESkewGrid, ...)` at `:570`, so a
native `openeye.oegrid.OESkewGrid` passes straight through.

- [ ] **Step 4: Add the Python wrapper**

In the `_cpp_*` alias block, after `_cpp_read_map = read_map`:

```python
_cpp_write_map = write_map
```

Then, immediately after the `read_map` wrapper Task 3 added:

```python
def write_map(path, grid, symops=""):
    """Write a grid as CCP4 or MRC, restoring the records OEWriteGrid drops.

    The file is written and verified under a temporary name and renamed onto
    ``path`` only once it reads back as the grid it came from, so a grid that
    cannot be written faithfully raises with ``path`` untouched rather than
    leaving a wrong map on disk or destroying a good one.

    A grid produced by :func:`wrap_and_pad_grid` is refused: its declared cell
    forces the written node count one higher per axis than the grid carries.

    :param path: Destination. The format follows the extension; ``.ccp4``,
        ``.mrc`` and ``.map`` are the extensions OpenEye writes.
    :param grid: Grid to write, an ``OESkewGrid``.
    :param symops: Symmetry text in the form :func:`read_map` returns, one
        triplet per line. Empty writes no symmetry block.
    :raises GridError: If the extension is not one OpenEye writes, if the write
        fails, if the re-read map differs from the grid in dimensions, cell,
        per-axis spacing, node 0 or any voxel, or if the verified temporary
        file cannot be renamed onto ``path``.
    :raises SymOpError: If ``symops`` is non-empty and does not parse.
    """
    _cpp_write_map(str(path), grid, symops)
```

- [ ] **Step 5: Re-export from the package**

In `python/maptitude/__init__.py`, add `write_map` to the
`from .maptitude import (...)` block under `# Convenience functions`, and
`"write_map"` to `__all__` immediately after `"read_map"`.

- [ ] **Step 6: Rebuild, refresh, run**

```bash
cmake --build build-debug -j
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
.venv/bin/python -m pytest tests/python/test_map_io.py -q
```

Expected: all tests pass.

```bash
touch swig/maptitude.i
cmake --build build-debug -j
/usr/bin/sed -n '2p' python/maptitude/maptitude.py
```

Expected: `# Version 4.5.0`.

- [ ] **Step 7: Run both suites**

```bash
.venv/bin/python -m pytest tests/python -q
ctest --test-dir build-debug --output-on-failure
```

Expected: zero failures in both.

- [ ] **Step 8: Commit**

```bash
git add swig/maptitude.i python/maptitude/maptitude.py python/maptitude/__init__.py tests/python/test_map_io.py
git commit -m "feat: expose write_map through the Python bindings"
```

---

## Task 6: Retire the Python loaders

**Risk tier:** standard — eight call sites across four files in two suites, plus a `conftest.py` deletion, with a score pin as the safety net.

**Files:**
- Modify: `benchmarks/helpers.py` (delete `load_mrc_grid` at :79, `_SYMOP_COMPONENT` at :110, `_is_symop_triplet` at :113, `extract_ccp4_symops` at :126, `load_ccp4_grid` at :155)
- Modify: `tests/python/conftest.py:8-15` (delete the `sys.path` inversion)
- Modify: `benchmarks/bench_accuracy.py:23-25`, `:42`, `:159`
- Modify: `benchmarks/bench_fc_density.py:16-17`, `:44`
- Modify: `benchmarks/bench_scoring.py:20-21`, `:146`, `:156`
- Modify: `tests/python/test_validation.py:124-129`, `:195`, `:308`, `:381-385`
- Modify: `tests/python/test_map_io.py` (append the metric-equivalence pin)

**Interfaces:**
- Consumes: `maptitude.read_map`, `maptitude.get_unit_cell`.
- Produces: nothing new. `benchmarks/helpers.py` keeps `ASSET_DIR`, `RESOLUTIONS`, `PUBLISHED_RSCC_RSR`, `MAPQ_QSCORES`, `load_mol`, `wrap_and_pad`, `LigandPred`, `ligand_mask` and `bench`.

- [ ] **Step 1: Write the metric-equivalence pin first, against the current loaders**

This is what makes the swap safe to land, so it has to exist and pass before
anything moves. Append to `tests/python/test_map_io.py`:

```python
def test_read_map_scores_the_same_as_the_retired_loader():
    """RSCC, RSR and Q on one asset must not move when the loader changes.

    Pinned against values computed through the loader being retired, so a
    difference here means the swap moved a score rather than just a call site.
    """
    from openeye import oechem

    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(str(_ASSET_DIR / "340d.cif"))
    assert oechem.OEReadMolecule(ifs, mol)

    result = read_map(_ASSET_DIR / "340d_2fofc.ccp4")
    cell = get_unit_cell(result.grid)
    symops = parse_symops(result.symops) if result.symops else None
    grid = maptitude.wrap_and_pad_grid(result.grid, mol, cell.a, cell.b, cell.c)

    calc = maptitude.fc_density(
        mol, grid, 1.60,
        maptitude.UnitCell(cell.a, cell.b, cell.c, 90.0, 90.0, 90.0),
        symops=symops)

    assert maptitude.rscc(mol, grid, 1.60, calc_grid=calc).overall == (
        pytest.approx(_EXPECTED_RSCC, abs=1e-9))
    assert maptitude.rsr(mol, grid, 1.60, calc_grid=calc).overall == (
        pytest.approx(_EXPECTED_RSR, abs=1e-9))
    assert maptitude.qscore(mol, grid, 1.60).overall == (
        pytest.approx(_EXPECTED_QSCORE, abs=1e-9))
```

The three `_EXPECTED_*` constants are measured, not guessed. Compute them
through the **retired** loader — the whole point is to pin what the old path
produced — with this scratch script, then paste the printed values into module
constants at the top of `tests/python/test_map_io.py`:

```bash
.venv/bin/python -u - <<'PY' > /tmp/claude/mapt/metric-pin.txt 2>&1
import sys
from pathlib import Path

root = Path("/Users/johnss51/Development/cpp/maptitude")
sys.path.insert(0, str(root / "benchmarks"))

from openeye import oechem
import maptitude
from helpers import load_ccp4_grid, wrap_and_pad

assets = root / "tests" / "assets" / "mapq"
mol = oechem.OEGraphMol()
ifs = oechem.oemolistream(str(assets / "340d.cif"))
assert oechem.OEReadMolecule(ifs, mol)

grid, cell_dims, symops_text = load_ccp4_grid(assets / "340d_2fofc.ccp4")
symops = maptitude.parse_symops(symops_text) if symops_text else None
grid = wrap_and_pad(grid, mol, cell_dims)
a, b, c = cell_dims
calc = maptitude.fc_density(
    mol, grid, 1.60, maptitude.UnitCell(a, b, c, 90.0, 90.0, 90.0),
    symops=symops)

print("_EXPECTED_RSCC = %r" % maptitude.rscc(mol, grid, 1.60, calc_grid=calc).overall)
print("_EXPECTED_RSR = %r" % maptitude.rsr(mol, grid, 1.60, calc_grid=calc).overall)
print("_EXPECTED_QSCORE = %r" % maptitude.qscore(mol, grid, 1.60).overall)
PY
echo "exit $?"
/bin/cat /tmp/claude/mapt/metric-pin.txt
```

- [ ] **Step 2: Run the pin and confirm it passes before any call site moves**

```bash
.venv/bin/python -m pytest tests/python/test_map_io.py::test_read_map_scores_the_same_as_the_retired_loader -q
```

Expected: PASS. A failure here means `read_map` and `load_ccp4_grid` do not
agree, and that has to be understood before the loaders are deleted — not after.

Note the one difference the two paths do have, and why it does not move a score:
`load_ccp4_grid` uses the `oeifstream` plus explicit-`OEGridFileType_CCP4`
overload, while `read_map` uses the path overload. Both dispatch to the same
CCP4 reader; the swap is deliberate, not an oversight.

- [ ] **Step 3: Move `tests/python/test_validation.py` onto `read_map`**

Replace the import at `:124-129` — the five-line comment justifying the
cross-suite import goes with it, since the import it justified is gone:

```python
from maptitude import get_unit_cell, read_map
```

placed with the other `maptitude` imports rather than after them.

At `:195` and `:308`, replace `load_mrc_grid(_ASSET_DIR / "390_emd_30342_A_z4.mrc")`
with:

```python
read_map(_ASSET_DIR / "390_emd_30342_A_z4.mrc").grid
```

At `:381-385`, replace the three-tuple unpack. The bundle no longer carries the
cell doubles, because the skew carrier holds them:

```python
        result = read_map(_ASSET_DIR / f"{pdb}_2fofc.ccp4")
        cell = get_unit_cell(result.grid)
        cell_dims = (cell.a, cell.b, cell.c)
        symops_list = parse_symops(result.symops) if result.symops else None
        grid = wrap_and_pad_grid(result.grid, mol, *cell_dims)
```

- [ ] **Step 4: Delete the `conftest.py` inversion**

`tests/python/test_validation.py:129` was the only test importing `helpers` at
all, and it imported exactly the two loaders being retired. Delete
`tests/python/conftest.py:8-15` in full — the three-line comment, the
`_BENCH_DIR` assignment and the `sys.path.insert` — leaving the file starting at
its `pytest.importorskip("openeye.oechem", ...)` line.

Then delete `import os` (`:3`) and `import sys` (`:4`), and the blank line that
separated them from `import pytest`. Those two are the file's only module-level
imports besides `pytest`, and the deleted block is their only use: the two
fixtures below (`aspirin_mol` at `:20-27`, `ethanol_mol` at `:30-37`) import
`oechem` inside their own bodies and touch neither. There is no `Path` import in
this file to remove.

- [ ] **Step 5: Move the five benchmark call sites**

`benchmarks/bench_accuracy.py` — drop `load_mrc_grid, load_ccp4_grid` from the
`helpers` import at `:22-25`, add `from maptitude import get_unit_cell, read_map`
alongside `import maptitude as mpt`, and rewrite `:42-43`:

```python
        result = read_map(ASSET_DIR / f"{pdb}_2fofc.ccp4")
        cell = get_unit_cell(result.grid)
        cell_dims = (cell.a, cell.b, cell.c)
        grid = wrap_and_pad(result.grid, mol, cell_dims)
        symops_text = result.symops
```

Then rewrite `:159`, in `_part_b` — the second call site in this file, and the
one an import-line-only edit leaves calling a function that no longer exists:

```python
    grid = read_map(ASSET_DIR / "390_emd_30342_A_z4.mrc").grid
```

`benchmarks/bench_fc_density.py` — drop `load_ccp4_grid` from the import at
`:16-17`, add the same `maptitude` import, and rewrite `:44-45` the same way.

`benchmarks/bench_scoring.py` — drop `load_mrc_grid, load_ccp4_grid` from
`:20-22`, add the same import, rewrite `:146`:

```python
    grid_em = read_map(ASSET_DIR / "390_emd_30342_A_z4.mrc").grid
```

and `:156-157`:

```python
    xr_map = read_map(ASSET_DIR / "340d_2fofc.ccp4")
    cell_xr_params = get_unit_cell(xr_map.grid)
    cell_xr = (cell_xr_params.a, cell_xr_params.b, cell_xr_params.c)
    sym_xr = xr_map.symops
    grid_xr = wrap_and_pad(xr_map.grid, mol_xr, cell_xr)
```

- [ ] **Step 6: Delete the loaders from `benchmarks/helpers.py`**

Remove `load_mrc_grid` (:79), `_SYMOP_COMPONENT` (:110), `_is_symop_triplet`
(:113), `extract_ccp4_symops` (:126) and `load_ccp4_grid` (:155), together with
the section comments that introduce only those functions. Remove `struct` and
`re` from the module imports if nothing else in the file uses them; keep every
other import. `wrap_and_pad` (:185) stays exactly as it is — its docstring
explains why it must not grow a second implementation of the padding path.

- [ ] **Step 7: Confirm nothing still references the retired names**

```bash
git grep -n -e load_ccp4_grid -e load_mrc_grid -e extract_ccp4_symops
```

Expected: no matches outside `docs/` and `CHANGELOG.md`.

- [ ] **Step 8: Run both suites and one benchmark**

```bash
.venv/bin/python -m pytest tests/python -q
ctest --test-dir build-debug --output-on-failure
.venv/bin/python benchmarks/bench_fc_density.py
```

Expected: zero test failures. The benchmark is run for its exit status and for
the absence of an import error — its numbers are not asserted here. If
`bms_bio` is not installed, the benchmark cannot run; say so in the report
rather than reporting it as passed.

- [ ] **Step 9: Commit**

```bash
git add benchmarks/helpers.py benchmarks/bench_accuracy.py benchmarks/bench_fc_density.py benchmarks/bench_scoring.py tests/python/conftest.py tests/python/test_validation.py tests/python/test_map_io.py
git commit -m "refactor: load maps through read_map and retire the Python loaders"
```

---

## Task 7: Range-check the scoped enums at the SWIG boundary

**Risk tier:** standard — two hand-written `in` typemaps in the wrapper layer, which every call through those enums passes.

**Files:**
- Modify: `swig/maptitude.i` (insert after the `OriginSource` enum, before the grid-operations declarations)
- Modify: `python/maptitude/maptitude.py` (regenerated)
- Modify: `tests/python/test_map_io.py` (append)

**Interfaces:**
- Consumes: `Maptitude::MapOp` (`swig/maptitude.i:656-661`) and `Maptitude::OriginSource` (added in Task 3).
- Produces: `ValueError` from Python for an out-of-range enum value; `TypeError` for a non-integer.

- [ ] **Step 1: Append the failing tests to `tests/python/test_map_io.py`**

```python
def test_combine_maps_rejects_an_out_of_range_op():
    """An out-of-range op used to return an all-zero grid with no error."""
    source = read_map(_DATA_DIR / "test_map.ccp4")
    other = read_map(_DATA_DIR / "test_map.ccp4")
    with pytest.raises(ValueError):
        maptitude.combine_maps(source.grid, other.grid, 99)


def test_combine_maps_rejects_a_non_integer_op():
    source = read_map(_DATA_DIR / "test_map.ccp4")
    other = read_map(_DATA_DIR / "test_map.ccp4")
    with pytest.raises(TypeError):
        maptitude.combine_maps(source.grid, other.grid, "ADD")


def test_combine_maps_still_accepts_every_valid_op():
    source = read_map(_DATA_DIR / "test_map.ccp4")
    other = read_map(_DATA_DIR / "test_map.ccp4")
    for op in (maptitude.MapOp.ADD, maptitude.MapOp.SUBTRACT,
               maptitude.MapOp.MIN, maptitude.MapOp.MAX):
        assert maptitude.combine_maps(source.grid, other.grid, op) is not None


def test_read_map_rejects_an_out_of_range_tiebreak():
    with pytest.raises(ValueError):
        read_map(_DATA_DIR / "test_map.ccp4", 99)


def test_read_map_still_accepts_both_tiebreaks():
    for tiebreak in (OriginSource.ORIGIN_RECORD, OriginSource.NXSTART):
        assert read_map(_DATA_DIR / "test_map.ccp4", tiebreak).grid is not None
```

- [ ] **Step 2: Run to verify they fail**

```bash
.venv/bin/python -m pytest tests/python/test_map_io.py -q -k "op or tiebreak"
```

Expected: `test_combine_maps_rejects_an_out_of_range_op` and
`test_read_map_rejects_an_out_of_range_tiebreak` fail — the first returns a grid
instead of raising, the second reads the map instead of raising.

- [ ] **Step 3: Add the two `in` typemaps**

A typemap applies only to declarations SWIG parses after it, so this block goes
immediately after the `OriginSource` enum Task 3 added and before both
`combine_maps` (currently near :979) and `read_map`.

```cpp
// SWIG's default scoped-enum conversion accepts any integer and casts it, so an
// out-of-range op reached the C++ switch and fell through to an all-zero grid
// with no error. These narrow the boundary to the declared enumerators.
%typemap(in) Maptitude::MapOp {
    if (!PyLong_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError,
                            "op must be one of maptitude.MapOp.ADD, "
                            ".SUBTRACT, .MIN or .MAX");
    }
    const long op_value = PyLong_AsLong($input);
    if (op_value == -1 && PyErr_Occurred()) SWIG_fail;
    if (op_value < 0 || op_value > 3) {
        PyErr_Format(PyExc_ValueError,
                     "MapOp value %ld is out of range; expected 0-3 "
                     "(ADD, SUBTRACT, MIN, MAX)", op_value);
        SWIG_fail;
    }
    $1 = static_cast<Maptitude::MapOp>(op_value);
}

%typemap(in) Maptitude::OriginSource {
    if (!PyLong_Check($input)) {
        SWIG_exception_fail(SWIG_TypeError,
                            "tiebreak must be maptitude.OriginSource."
                            "ORIGIN_RECORD or .NXSTART");
    }
    const long source_value = PyLong_AsLong($input);
    if (source_value == -1 && PyErr_Occurred()) SWIG_fail;
    if (source_value < 0 || source_value > 1) {
        PyErr_Format(PyExc_ValueError,
                     "OriginSource value %ld is out of range; expected 0-1 "
                     "(ORIGIN_RECORD, NXSTART)", source_value);
        SWIG_fail;
    }
    $1 = static_cast<Maptitude::OriginSource>(source_value);
}
```

- [ ] **Step 4: Rebuild, refresh, run**

```bash
cmake --build build-debug -j
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
.venv/bin/python -m pytest tests/python/test_map_io.py -q
```

Expected: all pass.

```bash
touch swig/maptitude.i
cmake --build build-debug -j
/usr/bin/sed -n '2p' python/maptitude/maptitude.py
```

Expected: `# Version 4.5.0`.

- [ ] **Step 5: Run both suites**

```bash
.venv/bin/python -m pytest tests/python -q
ctest --test-dir build-debug --output-on-failure
```

Expected: zero failures in both.

- [ ] **Step 6: Commit**

```bash
git add swig/maptitude.i python/maptitude/maptitude.py tests/python/test_map_io.py
git commit -m "fix: reject out-of-range scoped enum values at the SWIG boundary"
```

---

## Task 8: CHANGELOG and the minor version bump

**Risk tier:** standard — multi-file integration, which is the rubric's default and outranks the fact that no step changes logic. `low` is for single-file mechanical transcription where the plan holds the complete content to write; this task modifies nine tracked files through three different mechanisms — a hand-written CHANGELOG entry, `vrzn bump minor -y` across the locations in `vrzn.toml`, and a regeneration of `python/maptitude/maptitude.py` whose content the plan does not and cannot contain.

**Files:**
- Modify: `CHANGELOG.md` (insert a `## [0.5.0]` section after line 6, above `## [0.4.0]`)
- Modified by `vrzn`: `pyproject.toml`, `python/pyproject.toml`, `python/maptitude/__init__.py`, `CMakeLists.txt`, `include/maptitude/maptitude.h`, `swig/maptitude.i` (both the `MAPTITUDE_VERSION_*` defines and the `%pythoncode` `__version__`), `tests/python/test_maptitude.py`
- Modified by the rebuild: `python/maptitude/maptitude.py`

**Interfaces:**
- Consumes: nothing.
- Produces: version 0.5.0.

- [ ] **Step 1: Insert the CHANGELOG entry**

Insert between line 6 (`This project is pre-1.0: breaking changes may land in a minor release.`) and the `## [0.4.0]` heading:

```markdown
## [0.5.0]

The map I/O release. Maptitude now reads and writes CCP4/MRC files through its
own `read_map` and `write_map`, which preserve the two header records the
OpenEye grid I/O discards: the MRC2000 `ORIGIN` placement and the symmetry
block. The Python loaders that stood in for this in the benchmark suite are
gone.

### Added

- `read_map(path, tiebreak=OriginSource.ORIGIN_RECORD)`, returning a `MapFile`
  of `(grid, symops)`. The grid arrives positioned at the origin the file
  declares, and the symmetry text arrives in the newline-delimited form
  `parse_symops` accepts. Available from C++ and Python.
- `write_map(path, grid, symops="")`. It writes and verifies a temporary
  sibling of the destination and renames it on only once the file reads back as
  the grid it came from, so a grid that cannot be written faithfully raises
  with the destination untouched. Available from C++ and Python.
- `OriginSource`, the tiebreak selecting which record places a map when both
  `ORIGIN` and `NxSTART` are nonzero. `ORIGIN_RECORD` is the default.
- `compare_written_map` and `MAP_VERIFY_TOL` in `MapIO.h`, the predicate behind
  `write_map`'s verification and its relative tolerance. Public so a test can
  drive the comparison directly rather than having to manufacture a file that
  fails on each quantity. C++ only.

### Changed

- **EM density moves.** `read_map` places a map where its `ORIGIN` record says
  it belongs. On the one EM asset in the test suite that is 145 A from where
  the bare `OEReadGrid` puts it. Any score computed against an EM map's
  absolute position changes, and this is the point of the release: the previous
  placement was wrong.
- **A malformed symmetry block now raises `SymOpError`** where it was
  previously not read at all.
- **`write_map` defaults an absent space group to P1,** so an EM map written
  from a grid with no space group lands with `ISPG` 1 rather than 0. An unset
  space group is what makes `OEWriteGrid` double the cell and regrid the
  payload, so the alternative is a corrupted file.
- **An out-of-range `MapOp` or `OriginSource` now raises `ValueError`** at the
  Python boundary. An out-of-range op previously returned an all-zero grid with
  no error.

### Removed

- `benchmarks/helpers.py`'s `load_mrc_grid`, `load_ccp4_grid` and
  `extract_ccp4_symops`, replaced by `read_map`. `load_ccp4_grid` returned the
  three cell edges as a tuple; the skew carrier holds them, so call
  `get_unit_cell(grid)` instead.
- The `sys.path` inversion in `tests/python/conftest.py` that put `benchmarks/`
  on the test path. The only test that used it imported exactly the two loaders
  now retired.

### Known limits

- `write_map` refuses `wrap_and_pad_grid` output. The padded box declares a
  cell equal to its full sampled extent, which forces the written `NX` to equal
  `NC` and inflates the node count by one per axis on the way back in. The
  refusal is a `GridError` naming the node count; the destination is left
  untouched. Lifting it means rewriting the declared cell, which would stop the
  written box comparing same-geometry with the box in memory.
```

- [ ] **Step 2: Bump the version**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn bump minor -y
git status --short
```

Expected: 0.4.0 becomes 0.5.0 in the seven files `vrzn.toml` configures.
`python/maptitude/maptitude.py` is not a configured location — it is a build
output carrying its own copy of `__version__`, regenerated in the next step.

- [ ] **Step 3: Regenerate the proxy and confirm both suites**

```bash
cmake --build build-debug -j
/usr/bin/grep -n '__version__' python/maptitude/maptitude.py
/usr/bin/sed -n '2p' python/maptitude/maptitude.py
```

Expected: `__version__ = "0.5.0"` and `# Version 4.5.0`.

```bash
.venv/bin/python -c "import maptitude; maptitude.__loader__.rebuild()"
.venv/bin/python -m pytest tests/python -q
touch swig/maptitude.i
cmake --build build-debug -j
ctest --test-dir build-debug --output-on-failure
/usr/bin/sed -n '2p' python/maptitude/maptitude.py
```

Expected: zero failures in both suites, and `# Version 4.5.0` on the final check.

- [ ] **Step 4: Commit**

```bash
git add CHANGELOG.md pyproject.toml python/pyproject.toml python/maptitude/__init__.py python/maptitude/maptitude.py CMakeLists.txt include/maptitude/maptitude.h swig/maptitude.i tests/python/test_maptitude.py
git commit -m "chore: release 0.5.0 with the map I/O phase"
```
