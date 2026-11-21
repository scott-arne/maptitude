# Maptitude Remediation Phase 2: Map I/O and the OpenEye Contraction

**Status:** approved design, pending plan
**Predecessor:** `2026-08-20-maptitude-p1-design.md` (merged, released as 0.3.0)
**Compatibility budget:** free rein, pre-1.0. Breaking changes are permitted and
expected. No shims, no deprecation layers, no dual code paths.
**OpenEye target:** 2026.1.0 everywhere.

## Context

P1 made the build reproducible, established a three-tier test architecture, and
closed the memory-safety and input-validation findings. It deferred two things
to P2: whether OpenEye can read MRC natively, and how much of `GridOps.cpp`
should contract onto OpenEye's own grid operators.

The audit's DRY finding named a specific inversion: the Python test suite reaches
*upward* into `benchmarks/` for its map loaders, because the only working
MRC/CCP4 readers in the repository live there. P2 promotes those readers into the
library, in C++, and removes the inversion.

The standing principle from the owner is "we're supposed to be leveraging those
toolkits." P2 applies it wherever measurement supports it, and departs from it in
exactly one place where measurement does not. Both are documented below.

### Measured OpenEye behaviour

Every claim in this section was measured against OpenEye 2026.1.0 through
`.venv/bin/python` on this machine. Nothing here is inferred from documentation.

**`OEGridFileType` has no MRC member.** The complete enumeration is `Ascii`,
`CCP4`, `GRD`, `Grasp`, `XPLOR`, `UNDEFINED`. The repository already reads MRC
bytes through `OEGridFileType_CCP4` and patches the origin afterwards, because
OpenEye honours the CCP4 `NxSTART` records and ignores the MRC `ORIGIN` record.
This answers P1's deferred question: there is no native MRC reader to adopt.

**`OEReadGrid` is bit-faithful.** For a file written with a known float32
payload, the values returned by `OEReadGrid` are bit-identical to the bytes on
disk. The reader is trustworthy and P2 keeps it.

**`OEWriteGrid` resamples.** The written file is MODE 2 (float32) and exactly
`1024 + n*4` bytes, so this is not integer quantisation: the writer snaps the
grid onto the CCP4 integer lattice and resamples the payload before emitting it.
Measured consequences:

| input | damage |
|---|---|
| aligned grid, origin (0,0,0), spacing 1.0, values 0..124 | 124 of 125 voxels changed; residual +6.2e-4 at the bottom drifting to -6.3e-4 at the top |
| off-lattice grid, as `fc_density` and `wrap_and_pad_grid` produce | dims 9x9x8 to 9x9x9; min shifted (0.13, 0.11, -0.29) A; 111 of 125 spatial lookups wrong; worst absolute delta 1123.0 |
| far-offset grid, the EM case | min shifted 0.2 A in x and y |
| asset `1d26_2fofc.ccp4` | NSYMBT 640 to 0; cell (43.300, 43.300, 24.520) to (88.404, 88.404, 52.321), doubled; dims 49x49x28 to 49x49x29 on reread; z-min 0.533 to 0.451 |

No input avoids the resample: the aligned case is already lattice-aligned and is
still perturbed. Nothing applied to the output can repair it either, because the
resample happens inside `OEWriteGrid` before any byte exists to patch. This is
the single measurement that shapes P2's write path.

**The arithmetic operators are bit-identical to the C++ float loop.**
`OEAddScalarGrid`, `OESubtractScalarGrid`, and `OEMultiplyScalarGrid` each
produce results bit-identical to the corresponding float32 operation, leave the
second operand intact, and compute `grid1 op grid2`. Substituting them for the
loop in `src/GridOps.cpp` therefore moves no characterization pin.

**The operator set is small.** The complete scalar-grid operator inventory in
2026.1.0 is `OEAddScalarGrid`, `OESubtractScalarGrid`, `OEMultiplyScalarGrid`,
`OEDivideScalarGrid`, `OESetGrid`, `OESetGridValue`. There is no minimum, no
maximum, and no scalar multiply. `OEDivideScalarGrid` does not guard a zero
divisor: it yields `inf` or `nan` and returns `true`.

**`OEGridSameGeometry` has no Python binding.** It is a C++-only symbol, so
whether its criterion matches the arithmetic operators' internal criterion could
not be measured from Python. Section 4.4 handles this as an open question with a
test rather than an assumption.

### Asset inventory

Measured from the committed headers in `tests/assets/mapq/`:

| file | NxSTART | ORIGIN | NSYMBT |
|---|---|---|---|
| `1d26_2fofc.ccp4` | (0,0,0) | (0,0,0) | 640 |
| `340d_2fofc.ccp4` | (0,0,0) | (0,0,0) | 640 |
| `3q9g_2fofc.ccp4` | (0,0,0) | (0,0,0) | 1280 |
| `390_emd_30342_A_z4.mrc` | (0,0,0) | (145.825, 112.825, 120.517) | 0 |

No committed file sets both origin records to nonzero values, and no committed
file carries a binary extended header. Both cases therefore require synthesized
test inputs (Section 5.1).

## 1. Scope

### 1.1 In scope

1. A map I/O module in C++, exposed through SWIG: `read_map` and `write_map`.
2. Deletion of both Python `wrap_and_pad` reimplementations.
3. Deletion of the benchmarks map loaders and the `sys.path` inversion in
   `tests/python/conftest.py`.
4. Contraction of `combine_maps` ADD and SUBTRACT onto the OpenEye operators.
5. A SWIG range typemap for the scoped enums.
6. A test that no OpenEye diagnostic reaches stderr on a geometry mismatch.

### 1.2 Explicitly out of scope

- Any change to scoring signatures. `rscc`, `rsr`, `qscore`, `ediam`, and
  `coverage` keep their current parameter lists. The loader returns a bundle;
  callers destructure it and pass the pieces exactly as they do today.
- F7 (`AtomRadius::ADAPTIVE` throws in RSCC rather than being implemented).
  Deferred to the correctness phase.
- The two CI findings (fork-PR secrets, negative-only linkage checks). Deferred;
  the first needs a `pull_request_target` security decision from the owner.
- Non-orthorhombic cells. P1 Task 9 rejects them and P2 does not relax that.
- Grid formats other than CCP4/MRC. `read_map` and `write_map` handle the
  CCP4 layout only.

### 1.3 Invariants carried forward from P1

- Validation idiom: `!std::isfinite(x) || x <= 0.0`.
- The typed exception hierarchy in `include/maptitude/Error.h`:
  `StructureError`, `GridError`, `SymOpError`, `CellError`.
- Characterization pins do not move without an investigated cause.

## 2. The Read Path

### 2.1 Module boundary

New files: `include/maptitude/MapIO.h`, `src/MapIO.cpp`, `tests/cpp/test_map_io.cpp`,
`tests/python/test_map_io.py`. `src/MapIO.cpp` is added to the source list in
`CMakeLists.txt` alongside `src/GridOps.cpp` (line 72) and the test to
`tests/cpp/CMakeLists.txt`.

This is a new module rather than an extension of `Grid.h` because `Grid.h` is
grid mathematics -- indexing, interpolation, vector conversion -- and has no
file-format knowledge. (`tests/cpp/test_grid_io.cpp`, despite its name, covers
grid-to-vector conversion, not files.) File parsing carries its own dependency
set: binary layout, endianness, and symmetry-operator text.

### 2.2 API

```cpp
enum class OriginTiebreak { ORIGIN_RECORD, NX_START };

struct MapFile {
    std::unique_ptr<OESystem::OEScalarGrid> grid;
    double cell_a;
    double cell_b;
    double cell_c;
    std::string symops;
};

MapFile read_map(const std::string& path,
                 OriginTiebreak tiebreak = OriginTiebreak::ORIGIN_RECORD);
```

The voxel payload comes from `OEReadGrid(..., OEGridFileType_CCP4)`, which is
measured bit-faithful. maptitude parses the 1024-byte header itself for the three
fields OpenEye discards: cell edges at offset 40, `NSYMBT` at offset 92, and
`ORIGIN` at offset 196.

### 2.3 Origin resolution

Stated exhaustively, because this is the one place where the four input cases
each need a different answer:

1. `ORIGIN` nonzero and `NxSTART` zero: `ORIGIN` is used.
2. `NxSTART` nonzero and `ORIGIN` zero: `NxSTART` is used.
3. Both nonzero: `tiebreak` selects, defaulting to `ORIGIN_RECORD`.
4. Both zero: the origin is zero.

"Nonzero" is an exact comparison in both cases: a record is nonzero when any of
its three components differs from zero. `NxSTART` holds integers, so this is
unambiguous. `ORIGIN` holds floats, and an exact comparison is the right test
because the case being detected is "the writer filled this record in at all" --
a file with a genuine origin of exactly zero and a file that left the record
blank are indistinguishable, and both correctly resolve to a zero origin.

`read_map` does not raise on any of these four cases. The `tiebreak` parameter
changes the outcome in case 3 only; in cases 1 and 2 the nonzero record wins
regardless of what the caller passed. A consequence worth stating as an
invariant: `read_map` never yields a zero origin when the file carries a nonzero
origin record.

Origin is applied by setting the grid midpoints, matching what
`benchmarks/helpers.py:78-97` does today:
`XMid = origin_x + (XDim - 1) * spacing / 2`, and likewise for y and z.

### 2.4 Symmetry operators

`NSYMBT` bytes are read from offset 1024 and split into 80-character records.
The strict-ASCII guard from `benchmarks/helpers.py:119-145` is preserved
verbatim in intent: a record is kept only if all three comma-separated
components match the symop component grammar, and a decode failure yields an
empty string. Lossy decoding is not used -- dropping bytes could forge a valid
triplet out of binary data, and EM/MRC files reuse `NSYMBT` for a binary
extended header.

The surviving text is passed through `SymOp::ParseAll` before `read_map`
returns, so the returned `symops` string is always text that maptitude can
parse. A file whose symop block passes the ASCII guard but fails `ParseAll`
raises `SymOpError`.

### 2.5 Crossing SWIG

`MapFile` owns its grid through `unique_ptr` for native C++ callers, but the
struct is never wrapped as a SWIG C++ object. A single
`%typemap(out) Maptitude::MapFile` decomposes it:

1. `_maptitude_wrap_as_oe_grid($1.grid.release())` -- the existing hardened path
   at `swig/maptitude.i:529`;
2. a `(cell_a, cell_b, cell_c)` Python tuple;
3. the symops `str`;

assembled into a Python `namedtuple` named `MapFile`, with fields `grid`,
`cell`, and `symops`, defined in the `%pythoncode` block and re-exported from
`python/maptitude/__init__.py` alongside the other public names.

This shape is deliberate. A SWIG-wrapped C++ object that *owns* an
`OEScalarGrid` would re-open the cross-allocator surface that P1 Task 14 closed.
Routing the grid through the audited typemap and building the container in
Python keeps the only allocator boundary the one already reviewed.

## 3. The Write Path

### 3.1 API

```cpp
void write_map(const std::string& path,
               const OESystem::OEScalarGrid& grid,
               double cell_a, double cell_b, double cell_c,
               const std::string& symops = "");
```

`write_map` does not call `OEWriteGrid`. maptitude emits the file directly: a
1024-byte header, then `NSYMBT` bytes of 80-column symop records, then the
MODE 2 float32 payload.

This is the one place P2 departs from "leverage the toolkit," and the
justification is the measurement in the Context section: OpenEye's writer
resamples, which changes voxel values in every case tested and changes grid
dimensions for off-lattice input. A library that cannot write back a map it
just read is less useful than one that owns 150 lines of a fixed binary layout.

The read side still goes through OpenEye, which also supplies the test oracle:
because `OEReadGrid` is measured bit-faithful, "our writer is correct" is
checkable against an independent implementation rather than against itself.

### 3.2 Origin encoding

Exactly one of the two origin records is nonzero in any file maptitude writes.

- If every component of `origin / spacing` rounds to an integer within
  tolerance, `NxSTART` carries the origin and `ORIGIN` is zero. Both `read_map`
  and a raw `OEReadGrid` then place the grid correctly. The tolerance is
  `|q - round(q)| <= 1e-4` for `q = origin_i / spacing`, applied to all three
  axes; that is one ten-thousandth of a voxel, tight enough that a grid taking
  this branch is displaced by no more than 1e-4 times its spacing.
- Otherwise `NxSTART` is zero and `ORIGIN` carries the true minimum corner.
  `read_map` is exact. A raw `OEReadGrid` is displaced, because OpenEye ignores
  `ORIGIN`; this is unavoidable, since `NxSTART` is an integer record and cannot
  represent an off-lattice origin.

The invariant matters beyond tidiness: it means files maptitude writes never
present the ambiguous both-nonzero case, so the writer never depends on the
reader's tiebreak.

### 3.3 Header fields

| offset | field | value |
|---|---|---|
| 0 | nx, ny, nz | grid dimensions |
| 12 | mode | 2 (float32) |
| 16 | NxSTART, NySTART, NzSTART | per Section 3.2 |
| 28 | MX, MY, MZ | `round(cell / spacing)` per axis |
| 40 | cell a, b, c | caller's values |
| 52 | cell alpha, beta, gamma | 90, 90, 90 |
| 64 | MAPC, MAPR, MAPS | 1, 2, 3 |
| 76 | DMIN, DMAX, DMEAN | computed from the payload |
| 88 | ISPG | 1 -- see Section 3.6 |
| 92 | NSYMBT | `80 * record_count` |
| 196 | ORIGIN | per Section 3.2 |
| 208 | stamp | `MAP ` |
| 212 | MACHST | little-endian IEEE |
| 216 | RMS | computed from the payload |
| 220 | NLABL | 0 -- see Section 3.6 |

Every header byte not listed above is written as zero. The cell is a required
parameter, not inferred from grid extent: inferring it is what produces an
88.404 from a 43.300. Angles are fixed at 90 degrees, consistent with the
orthorhombic-only constraint P1 Task 9 enforces.

### 3.6 What the round trip does not preserve

The bundle carries grid, cell, and symops, so those are what a round trip
preserves. Two header fields are outside it and are therefore written as
constants rather than carried through:

- **ISPG** (space group number, offset 88) is written as 1. maptitude treats the
  80-column symop records as the authoritative symmetry description -- they are
  what `SymOp::ParseAll` consumes and what every downstream metric uses -- and
  the bundle has no field for the space group number. A file read and rewritten
  keeps its symmetry *operators* and loses its space group *number*.
- **NLABL and the label records** (offsets 220 and 224, provenance text) are
  written as zero and empty. They carry no crystallographic content.

Both are candidates for a later phase if a consumer needs them; neither affects
any metric maptitude computes. The exit criterion in Section 7 names the
preserved field set explicitly so that this limit is not read as a defect later.

### 3.4 Endianness

The payload and header are written little-endian with the matching `MACHST`. A
big-endian host raises rather than writing. No supported platform is big-endian,
and a hardcoded little-endian `MACHST` beside native-order floats would corrupt
silently; an untested byte-swap path would be worse than an honest refusal.

### 3.5 Validation

- Non-finite or non-positive `cell_a`, `cell_b`, or `cell_c` raises `CellError`,
  using the P1 idiom.
- A nonempty `symops` that `SymOp::ParseAll` rejects raises `SymOpError` before
  any byte is written. No partial file is left behind.
- A path that cannot be opened for writing raises `GridError`.

## 4. Consolidation

### 4.1 The `wrap_and_pad` duplication is three-way

Three implementations of the same algorithm exist, and they disagree on the
empty-molecule case:

| implementation | behaviour with zero heavy atoms |
|---|---|
| C++ `wrap_and_pad_grid` (`src/GridOps.cpp`) | raises `StructureError` (P1 Task 12) |
| `benchmarks/helpers.py:178-244` | returns the grid unchanged |
| `tests/python/test_validation.py:130-196` | `ZeroDivisionError`; no guard at all |

Apart from formatting and that guard, the two Python copies are algorithmically
identical to each other. Both are deleted. Call sites repoint to
`maptitude.wrap_and_pad_grid`: `benchmarks/bench_accuracy.py:44`,
`benchmarks/bench_fc_density.py:44`, `benchmarks/bench_scoring.py:156`, and
`tests/python/test_validation.py:481`. The Python signature takes `cell` as a
3-tuple where the C++ function takes three doubles, so each call site unpacks.

The behaviour change is intended: after this, an empty molecule raises
`StructureError` from every entry point. A benchmark that hits it should fail
rather than silently measure an unpadded grid.

### 4.2 Retire the benchmarks loaders

`load_mrc_grid`, `load_ccp4_grid`, and `extract_ccp4_symops` are deleted from
`benchmarks/helpers.py`. Call sites move to `read_map`:
`bench_accuracy.py:42,159`, `bench_fc_density.py:42`, `bench_scoring.py:145,155`,
`test_validation.py:293,404,477`.

The `sys.path` block at `tests/python/conftest.py:8-15` is removed.
`tests/python/test_validation.py:127` was its only consumer, so the layering
inversion disappears rather than being redirected.

### 4.3 GridOps arithmetic

`combine_maps` ADD becomes `OEAddScalarGrid` and SUBTRACT becomes
`OESubtractScalarGrid`, each applied to a copy of `lhs`. Both are measured
bit-identical to the float32 loop, so no pin moves.

Everything else keeps its loop, for a reason that is a property of OpenEye's
operator set rather than a preference:

- MIN and MAX: no OpenEye minimum or maximum grid operator exists.
- `scale_map`: no scalar-multiply operator exists.
- `diff_to_calc`: computing `obs - 2*diff` through OpenEye would require a second
  full-grid temporary and three passes to replace one fused pass.

The honest size of this item is roughly fifteen lines. The arithmetic
contraction was never the substantial part of P2; map I/O is.

### 4.4 The OpenEye geometry warning

`combine_maps` pre-checks with `OEGridSameGeometry` and throws its own
`GridError` with a descriptive message, so a mismatched pair does not reach an
OpenEye operator and does not trigger the warning.

What is not verified: `OEGridSameGeometry` has no Python binding, so there is no
measurement that its criterion matches the operators' internal criterion. The
deliverable is therefore a test (Section 5.1) that captures stderr and asserts no
OpenEye output across every mismatch case. That pins the property regardless of
which mechanism supplies it.

If the test shows the criteria differ, the fallback is an RAII guard that lowers
`OEThrow`'s level around the call and restores it. It is the fallback rather than
the default because `OEThrow`'s level is process-global mutable state, which is
the same hazard class P1 Task 15 addressed for the FFTW planner.

### 4.5 SWIG scoped-enum range typemap

An `in` typemap for `Maptitude::MapOp` and `Maptitude::AtomRadius` rejects
out-of-range values with a typed Python error naming the valid members, in place
of the raw SWIG message. The same typemap covers the currently unguarded setters
at `swig/maptitude.i:724-739`. This closes audit finding N8, where
`atom_radius=3.5` surfaced a raw SWIG diagnostic.

## 5. Testing

### 5.1 C++ (`tests/cpp/test_map_io.cpp`)

**Round trip.** For each of the four committed assets: `read_map`, `write_map`,
`read_map` again. Assert bit-exact float32 values, exact dimensions, spacing and
origin, cell equality, and symop text that reparses to an equal
`std::vector<SymOp>`. This test is the writer's entire justification.

**Origin encoding branches.** An aligned synthetic grid must place the origin in
`NxSTART` with `ORIGIN` zero, and must land correctly even under a raw
`OEReadGrid`. An off-lattice synthetic grid must place it in `ORIGIN` with
`NxSTART` zero and be exact under `read_map`.

**Origin tiebreak, all five cases:** `ORIGIN` only, `NxSTART` only, both with the
default, both with the override, neither. No committed asset sets both records,
so these require synthesized headers.

**Binary extended header guard.** An MRC-style file whose `NSYMBT` block holds
non-ASCII bytes must yield empty symops rather than a forged triplet. No
committed asset exercises this guard today; it requires a synthesized file.

**Validation.** On read: a missing path raises `GridError`, and a file whose
symop block survives the ASCII guard but fails `SymOp::ParseAll` raises
`SymOpError` (Section 2.4). On write: non-positive and non-finite cell
components raise `CellError`, and unparseable symops raise `SymOpError` and
leave no file on disk.

**No OpenEye diagnostic.** Capture stderr, run every `combine_maps` geometry
mismatch case, assert the capture is empty.

### 5.2 Python (`tests/python/test_map_io.py`)

The namedtuple's field names and attribute access; `.grid` being a native
`openeye.oegrid.OEScalarGrid`; one asset round trip; the `tiebreak` parameter
being reachable from Python.

Separately, `atom_radius=3.5` and an out-of-range integer must raise a typed
maptitude error whose message names the valid values.

### 5.3 Regression posture

The baseline to hold is ctest 239/239 and pytest 114 passed, plus the new tests.

No characterization pin should move. The ADD/SUBTRACT substitution is measured
bit-identical to the loop it replaces, so a moved pin is a finding to
investigate, not a pin to update.

`tests/python/test_wrapper_hygiene.py:255` pins `wrap_and_pad_grid(...) is obs`
-- the identity return when no padding is needed. P2 does not change that
contract.

### 5.4 Build hygiene

The SWIG target reports "Built target" without regenerating
`maptitudePYTHON_wrap.cxx` after a header under `include/maptitude/` changes.
Every task touching a header must `touch swig/maptitude.i` to force
regeneration, and must confirm that line 2 of the generated proxy reads
`# Version 4.5.0`. `/opt/homebrew/bin/swig` is 4.5.0 and is what `cmake --build`
uses; `.venv/bin/swig` is 4.4.1 and produces a different, wrong proxy.

For pytest, install the built artifacts directly rather than through
`loader.rebuild()`, which invokes the wrong SWIG:

```
cp build-debug/swig/_maptitude.so .venv/lib/python3.11/site-packages/maptitude/_maptitude.so
cp build-debug/swig/_maptitude.py .venv/lib/python3.11/site-packages/maptitude/maptitude.py
```

## 6. Sequencing

1. `MapIO.h` / `MapIO.cpp` read path, with C++ tests and the synthesized fixtures.
2. Write path, with the round-trip tests.
3. SWIG exposure: the `MapFile` out typemap and the Python namedtuple.
4. Retire the benchmarks loaders and the `conftest.py` inversion.
5. Delete both Python `wrap_and_pad` copies and repoint call sites.
6. GridOps arithmetic contraction plus the stderr-capture test.
7. SWIG scoped-enum range typemap.
8. CHANGELOG and minor version bump via `vrzn bump minor -y`.

Steps 1 through 3 are ordered by dependency. Steps 4 through 7 are independent of
each other and depend only on step 3.

## 7. Exit Criteria

- `read_map` and `write_map` exist in C++ and are reachable from Python.
- Round trip through `write_map` and `read_map` is bit-exact for voxel values and
  exact for geometry, cell, and symops, on all four committed assets. ISPG and
  the label records are outside this set by design (Section 3.6).
- No Python reimplementation of `wrap_and_pad` remains in the repository.
- No map-loading helper remains in `benchmarks/helpers.py`.
- `tests/python/conftest.py` does not modify `sys.path`.
- ctest and pytest pass at or above the P1 baseline with no pin moved.
- CHANGELOG records the breaking changes; the minor version is bumped.

## 8. Risks

**maptitude now owns a file-format writer.** Mitigated by the oracle: OpenEye's
reader is measured bit-faithful, so correctness is checked against an independent
implementation. Bounded by scope: CCP4 MODE 2 is a fixed 1024-byte layout, and
P2 writes no other format.

**Two test groups rely on synthesized fixtures.** The origin tiebreak and the
binary-extended-header guard have no committed asset that exercises them. The
fixtures must be constructed from documented header offsets, and a fixture that
is wrong will pin the wrong behaviour. Mitigation: each synthesized fixture is
asserted to load correctly through `read_map` before its specific property is
tested.

**The `OEGridSameGeometry` criterion is unverified.** Section 4.4 carries this
openly, with a test that pins the observable property and a documented fallback.

**Deleting the Python `wrap_and_pad` copies changes benchmark behaviour on
empty molecules.** Intended, and covered by the C++ contract from P1 Task 12,
but it will surface as a new exception rather than a silent pass if any
benchmark input has zero heavy atoms.
