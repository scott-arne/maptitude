# Maptitude Map I/O Design

**Date:** 2026-08-31
**Phase:** P2, map I/O
**Supersedes:** `2026-08-28-maptitude-map-io-design.md`, whose central section
mandated a self-authored CCP4 writer on a premise this phase's measurements
falsified. See §2.3.

---

## 1. Scope

**In scope**

- `read_map` and `write_map`, implemented in C++ (`include/maptitude/MapIO.h`,
  `src/MapIO.cpp`) and exposed through SWIG.
- Retiring the three map loaders in `benchmarks/helpers.py` onto `read_map`,
  and deleting the `sys.path` inversion in `tests/python/conftest.py` that
  exists only to reach them.
- A range-checking SWIG typemap for the library's scoped enums.

**Out of scope**

- Reflection input. `OEReadMTZ` and `OEReadCIFGridFile` exist in OpenEye
  2026.1.0 and are worth using, but structure factors to density is a
  different phase with different failure modes.
- Working around OpenEye's EM write path beyond the record patch in §4. On the
  five file-read fixtures the patch round-trips a bit-exact payload with no
  measured difference in cell, spacing or node 0; a placement `ORIGIN`'s float32
  cannot hold comes back quantized, inside the tolerance §4 verifies at. A grid
  the patch cannot carry faithfully raises rather than being papered over.

**Deleted from the superseded spec**

- The self-authored 1024-byte CCP4 writer. Its premise — "the resample happens
  inside `OEWriteGrid` before any byte exists to patch" — is false for the skew
  carrier. §2.3 shows the measurement that settled it.
- The `MapFile` struct's three cell doubles. The skew carrier holds cell
  edges, angles and space group natively, so the bundle is `{grid, symops}`.

---

## 2. What the measurements establish

Everything in this section was measured against OpenEye 2026.1.0 in this
repository's `.venv`, using the four assets in `tests/assets/mapq` plus
`tests/data/test_map.ccp4`. Probe scripts are throwaway and live outside the
tree. The design below rests on these numbers, so they are recorded rather
than summarized.

Where a question no fixture answers turned out to be load-bearing, it was
measured on a **synthetic variant**: `tests/data/test_map.ccp4` with specific
header words rewritten and everything else left alone. Placement and sampling
are computed by the reader from the header, so a variant is a sound instrument
for those and is not used for anything else. Each is labelled where it appears.

The write measurements in §2.2 to §2.4 also use grids that exist only in
memory: `wrap_and_pad_grid` and `fc_density` output on three fixtures, and
grids built directly through `SetDim`/`SetUnitCell`/`SetMid` to vary one
property at a time. These are the grids `write_map` will actually be handed, so
they are the subject rather than a stand-in for one.

Header words are 1-indexed and 4 bytes wide, per the CCP4/MRC layout:
1-3 `NC/NR/NS`, 4 `MODE`, 5-7 `NCSTART/NRSTART/NSSTART`, 8-10 `NX/NY/NZ`,
11-13 cell edges (float), 14-16 cell angles, 17-19 `MAPC/MAPR/MAPS`,
20-22 `AMIN/AMAX/AMEAN`, 23 `ISPG`, 24 `NSYMBT`, 25 `LSKFLG`,
50-52 `ORIGIN` (MRC2000, float), 53 `MAP`, 54 `MACHST`, 55 `ARMS`,
56 `NLABL`. The file is `[1024-byte header][NSYMBT bytes of 80-char symop
records][payload]`.

### 2.1 What `OEReadGrid` into an `OESkewGrid` produces

| asset | file `NC/NR/NS` | file `NX/NY/NZ` | `NxSTART` | grid dim | cell edges | spacing | `ISPG` / carrier SG | `NSYMBT` | file `ORIGIN` | first node lands at |
|---|---|---|---|---|---|---|---|---|---|---|
| `1d26_2fofc.ccp4` | (48, 48, 24) | (48, 48, 24) | (0, 0, 0) | (49, 49, 25) | (43.3, 43.3, 24.52) | (0.902083, 0.902083, 1.021667) | 96 / 96 | 640 = 8x80 | (0, 0, 0) | (0, 0, 0) |
| `340d_2fofc.ccp4` | (60, 60, 36) | (60, 60, 36) | (0, 0, 0) | (61, 61, 37) | (43.18, 43.18, 25.12) | (0.719667, 0.719667, 0.697778) | 96 / 96 | 640 = 8x80 | (0, 0, 0) | (0, 0, 0) |
| `3q9g_2fofc.ccp4` | (36, 36, 60) | (36, 36, 60) | (0, 0, 0) | (37, 37, 61) | (32.867, 32.867, 55.413) | (0.912972, 0.912972, 0.92355) | 98 / 98 | 1280 = 16x80 | (0, 0, 0) | (0, 0, 0) |
| `390_emd_30342_A_z4.mrc` | (89, 81, 63) | (89, 81, 63) | (0, 0, 0) | (90, 82, 64) | (99.057, 90.153, 70.119) | (1.113, 1.113, 1.113) | 0 / unset | 0 | (145.825, 112.825, 120.517) | **(0, 0, 0)** |
| `tests/data/test_map.ccp4` | (21, 21, 21) | **(42, 42, 42)** | **(-10, -10, -10)** | (21, 21, 21) | (21.0, 21.0, 21.0) | (0.5, 0.5, 0.5) | 146 / 146 | 0 | (0, 0, 0) | **(-5, -5, -5)** |

Read off the table:

- **Sampling is `cell / NX`, per axis.** Not `cell / (dim - 1)`. The two
  coincide on the four `mapq` assets and only there, because all four have
  `NC == NX`; the fifth fixture separates them, and `cell/(dim-1)` gives 1.05
  against a measured and committed 0.5. `GetSpacing()` returns a single float
  and cannot express the anisotropy the first three assets carry.
- **Node count is `NC + 1` when `NC == NX`, and `NC` otherwise.** A whole-cell
  map omits the periodic image at index `NX`, and the reader closes the span;
  a sub-block map has no wraparound to close. *Synthetic variant, `test_map`
  with only `NX` rewritten:* `NX = 21` gives dim 22 and spacing 1.0; `NX = 42`
  gives dim 21 and spacing 0.5; `NX = 84` gives dim 21 and spacing 0.25. One
  file, one word, both branches of the rule.
- **`NxSTART` is applied, per axis, as `start * spacing`.** `test_map` has
  `NxSTART = (-10, -10, -10)` and its first node lands at exactly -5.0 on each
  axis. *Synthetic variant with distinct starts:* `(-10, -6, -2)` gives
  (-5, -3, -1). **`read_map` therefore does not compute this placement — the
  reader has already done it.**
- **`MAPC/MAPR/MAPS` is honoured.** *Synthetic variant:* the same
  `NxSTART = (-10, -6, -2)` record under `MAPC/MAPR/MAPS = (3, 1, 2)` places
  the first node at (-3, -1, -5) — column to Z, row to X, section to Y — and
  not at the (-5, -3, -1) an ignored permutation would give. All five fixtures
  are (1, 2, 3), so this is the only measurement of a permuted order, but it
  discriminates: **the permutation is the reader's business, not `read_map`'s.**
- **`ORIGIN` is discarded, in every combination measured.** The EM map's
  density is placed 145 A from where its file says it belongs. *Synthetic
  variants:* `ORIGIN = (7,7,7)` with a zero start still reads at (0, 0, 0), and
  with `NxSTART = (-10,-10,-10)` still reads at (-5, -5, -5). So the record is
  not merely losing a tiebreak — it is never consulted. **This is the single
  coordinate-placement behavior `read_map` exists to correct.**
- **Cell edges, cell angles and the space group survive.** `GetSpaceGroup()`
  returns the `ISPG` number itself (96, 98, 146 above). The EM map has no
  space group and `HasSpaceGroup()` is false.
- **The symmetry block is discarded.** `OEReadGrid` exposes no symop text.

**The symmetry block's format**, read directly from the `NSYMBT` bytes at
offset 1024: fixed 80-byte records, space-padded to the full width, **with no
newline or other separator**. `1d26` and `340d` carry 8 records beginning
`'x,y,z'`, `'-y+1/2,x+1/2,z+3/4'`; `3q9g` carries 16 beginning `'x,y,z'`,
`'-y,x+1/2,z+1/4'`. The EM map and `test_map` carry none.

**`parse_symops` is newline-delimited and cannot read that block as-is.**
Handing it the raw 640 bytes raises `SymOpError` ("must have exactly 3
components") because the whole block reads as one record. Split at 80, strip,
join with `\n`, and the same bytes parse to 8 operators. Measured further:
`""` and whitespace-only yield 0 operators without raising, blank lines
between records are skipped, and a non-triplet, a 2- or 4-component record, or
a bad coefficient each raise `SymOpError`. §3.1 fixes the assembled form on
that basis.

### 2.2 What `OEWriteGrid` from an `OESkewGrid` produces

| grid written | outcome |
|---|---|
| `1d26`, `340d`, `3q9g` as read | payload **bit-exact** (60025 / 137677 / 83509 voxels); header identical but for `NC/NR/NS` each +1, `NSYMBT -> 0`, `NLABL -> 0`; idempotent from pass 1 |
| `fc_density` output | payload **bit-exact**; `NC/NR/NS` (49, 49, 25), `NX/NY/NZ` (48, 48, 24), cell (43.3, 43.3, 24.52), `ISPG` 96, `NSYMBT` 0 |
| `wrap_and_pad_grid` sub-box | dim (29, 43, 26) -> (29, 43, 29); cell (26.16042, 38.78958, 26.56333) -> (52.32083, 77.57916, 52.32083); `ISPG` 146; payload 32422 -> 36163, **regridded** |
| `390_emd` EM map | `NX/NY/NZ` 89 -> 182, 81 -> 166, 63 -> 130; cell 99.057 -> 202.566, 90.153 -> 184.758, 70.119 -> 144.69; `ISPG` 0 -> 146; `ORIGIN` -> (0, 0, 0); `AMEAN` 0.00705 -> 0.0; `ARMS` 0.0 -> 1.0; payload 472320 -> 490945 |

So the bare write is already correct in payload for the four grids that carry
a space group, and destructive for the two that do not.

**The control that matters.** The superseded spec's damage measurement was
taken on an `OEScalarGrid`. Repeating it: writing `1d26` through an
`OEScalarGrid` takes dim (49, 49, 28) -> (49, 49, 29) and size 67228 -> 69629,
reproducing the original finding. The same map through the skew carrier is
bit-exact. **The carrier is the difference.**

### 2.3 The mechanism, established by fault injection

Two groups had emerged in §2.2: every grid that wrote cleanly there carried a
space group, and every grid that was mangled lacked one. That correlation does
not identify a cause, so the space group was flipped on one grid from each
group with nothing else changed.

| grid | space group | outcome |
|---|---|---|
| `fc_density` output | 96, as produced | **clean, bit-exact**; `NX/NY/NZ` (48, 48, 24) |
| the same `fc_density` output | `SetSpaceGroup(0)` | **mangled**: cell -> (88.4042, 88.4042, 52.3208), dim (49, 49, 25) -> (49, 49, 29), `NX/NY/NZ` (98, 98, 58), `ISPG` 146 |
| `wrap_and_pad` sub-box | unset | mangled: cell -> (52.3208, 77.5792, 52.3208), `ISPG` 146 |
| the same sub-box | `SetSpaceGroup(96)` | cell preserved; dim (29, 43, 26) -> (30, 44, 27); header wrote `NX == NC` |
| the same sub-box | `SetSpaceGroup(1)` | as above, `ISPG` 1 |

The flip reverses the outcome in both directions, so the missing space group
is the cause and not a symptom. The 88.4042 the injected failure produces is
the same 88.404 the superseded spec recorded for its `OEScalarGrid` case — the
two are the same defect.

The mangled write is not a partial write. It returns `true`, and the header it
leaves describes a different grid: on the `wrap_and_pad` sub-box, `NC/NR/NS`
(29, 43, 29) against a z dim of 26, `NX/NY/NZ` and the cell both doubled, and
`ISPG` 146 — a space group belonging to `tests/data/test_map.ccp4`, which the
measuring process never opened. Setting a space group is therefore not a
cosmetic default but the difference between a map and a plausible-looking
artefact. `OEWriteGrid` returned `true` over that file, so the return value did
not distinguish it from a good write.

The residual after setting a space group is confined to one grid kind: on the
sub-box the header writes `NX/NY/NZ == NC/NR/NS`, which drives §2.1's
`dim = NC + 1` branch on re-read. §2.4 measures whether writing `NC/NR/NS - 1`
back repairs it. It does not.

`SetSpaceGroup(0)` makes `HasSpaceGroup()` return false; zero means unset, not
"space group 0". The predicate is a sound guard in the other direction too —
on all four grids measured (`1d26` as read, the EM map, the `wrap_and_pad` box,
`fc_density` output) it reports false exactly when `GetSpaceGroup()` is 0, and
flips to true on `SetSpaceGroup(1)`.

### 2.4 The record patch, and the `NX` patch that had to be dropped

An earlier draft of this section reported dim, cell and payload for each
patched write and concluded the patch was sufficient. Those are also the three
quantities §4's verify step compares, so re-taking the measurement with
per-axis spacing and node 0 added was the discriminating test. It reverses the
conclusion for one of the three grids.

Each grid written with space group 1 when unset, then `NX/NY/NZ` <- `dim - 1`:

| grid | dim / cell / voxels | per-axis spacing | node 0 |
|---|---|---|---|
| `wrap_and_pad` sub-box | all preserved | **(0.902083, 0.902083, 1.021667) -> (0.934301, 0.923561, 1.062533)** | **(22.1148, 13.8433, 1.1502) -> (23.3575, 13.8534, 1.0625)** |
| `fc_density` output | all preserved | preserved | preserved |
| `390_emd` EM map | all preserved | preserved | preserved |

And the same three grids with no `NX` patch at all:

| grid | dim / cell / voxels | per-axis spacing | node 0 |
|---|---|---|---|
| `wrap_and_pad` sub-box | **dim (29, 43, 26) -> (30, 44, 27), voxels 32422 -> 35640**; cell preserved | preserved | (22.1148, 13.8433, 1.1502) -> (22.5521, 13.5312, 1.0217) |
| `fc_density` output | all preserved | preserved | preserved |
| `390_emd` EM map | all preserved | preserved | preserved |

Neither table applies the `ORIGIN` patch — they isolate the `NX` patch, which
is what they were taken to settle. Their node-0 columns are therefore the bare
reader's placement, not what §4's path produces; the full-path numbers are in
the table below and in "But §4 does not do a bare write".

Three readings, and the third is the one that changes the design.

**The `NX` patch is a no-op on the two grids that work.** `fc_density` output
and the EM map round-trip identically with it and without it, because for a
whole-cell grid `dim - 1` is already what `OEWriteGrid` emitted.

**On the sub-box it does not repair the write, it hides it.** Unpatched, the
failure is loud: the node count and the voxel count both change, and any
comparison of either catches it. Patched, dim, cell and voxel count all match
while the spacing is wrong by 3.6% on x and the grid sits 1.24 A away. The
patch converts a detectable corruption into an undetectable one, and §4's
verify step as previously written would have signed the corrupted file off.

**So the `NX` patch is dropped.** What remains is the space group when unset,
the symop block, and `ORIGIN` — none of which is derived from a node-count
convention. The `wrap_and_pad` sub-box then fails the widened verify of §4 on
dim and voxel count, and `write_map` raises, which is the specified behaviour
for a grid it cannot write faithfully. Node 0 is not among the quantities it
fails on once `ORIGIN` is patched, for the reason set out below.

The symop and `ORIGIN` patches are unaffected and were measured separately:
`fc_density` output written with symops carries `NSYMBT` 160 bytes reading back
as `['x,y,z', '-y+1/2,x+1/2,z+3/4']`, and the EM map written with `ORIGIN`
restored carries (145.825, 112.825, 120.517) in words 50-52, matching the
source.

**Every file-read fixture through the full §4 path.** §2.2 measures the bare
`OEWriteGrid`; this is the patched write §4 actually specifies, over all five
fixtures with one evidence shape. Each grid is read via `read_map` — not the
bare reader, so the EM map starts at its `ORIGIN` rather than at zero — then
copied, given space group 1 when unset, written, patched, and re-read via
`read_map`:

| fixture | `ISPG` in | dim / voxels | cell | per-axis spacing | node 0 |
|---|---|---|---|---|---|
| `1d26` | 96 | (49, 49, 25) / 60025 | exact | exact | (0, 0, 0) exact |
| `340d` | 96 | (61, 61, 37) / 137677 | exact | exact | (0, 0, 0) exact |
| `3q9g` | 98 | (37, 37, 61) / 83509 | exact | exact | (0, 0, 0) exact |
| `390_emd` EM | none, defaults to 1 | (90, 82, 64) / 472320 | exact | exact | (145.825, 112.825, 120.517) exact |
| `test_map.ccp4` | 146 | (21, 21, 21) / 9261 | exact | exact | (-5, -5, -5) exact |

"exact" is a zero relative difference, not a tolerance pass. The EM row is the
one that exercises the `ORIGIN` patch on a real fixture — the other four have
node 0 at the cell origin, so nothing is patched and nothing is at risk. This
is the measurement behind §4's claim that every grid read from a file
round-trips on these five; `test_map.ccp4` is included here rather than only in
§9 because it is the fixture that carries `NC != NX`.

**Why the sub-box cannot be written as it stands.** Its declared cell is
`dim * spacing` per axis, so `cell / spacing` equals `dim`, so any `NX` that
preserves the spacing also equals `NC` and trips the `dim = NC + 1` branch. The
two constraints cannot both be met while the declared cell stands. That is the
whole of the obstruction: run through §4's path, the box fails on dim
(29, 43, 26) -> (30, 44, 27) and voxel count 32422 -> 35640, and on nothing
else — cell, per-axis spacing and node 0 all come back exact. §9 records the
route that would lift it and what that route costs.

**A fractional node 0 is not a second obstruction, though a bare write says it
is.** Each of the three `wrap_and_pad_grid` outputs measured does sit off its
parent's node lattice — `1d26` (24.515, 15.346, 1.126) spacings, `340d`
(32.789, 20.956, 2.682), `3q9g` (20.960, -2.619, 9.259) — and `NCSTART` is an
integer field, so a *bare* write cannot encode it. Building one grid whose node 0 lands at -12.5 spacings and
two at -13.0 and -12.0, everything else held fixed, the first re-reads half a
voxel away (-13.2817 -> -12.7504) and the other two are exact.

**But §4 does not do a bare write, and that reverses the conclusion.** Step 4
patches `ORIGIN` <- node 0 and step 5 verifies against a `read_map` re-read,
whose §3.1 policy shifts node 0 onto `ORIGIN`. Re-measuring the same three
grids through that path, all three are writable: the half-integer grid writes
`NCSTART` -12, re-reads bare at -12.7504, and recovers -13.2817 exactly once
`ORIGIN` is applied. The same holds for the sub-box's node 0, which recovers to
(22.1148, 13.8433, 1.1502). **`NCSTART`'s rounding is overwritten by `ORIGIN`
under `read_map`'s default `ORIGIN_RECORD` tiebreak**, which is the only
resolution §4's verify uses. So integrality does not constrain `write_map`; the
constraint on node 0 is float32 representability, below.

The tiebreak qualifier is load-bearing, not a formality. A file `write_map`
produces from a fractional node 0 carries the position in `ORIGIN` alone, and
there only to float32 — `NCSTART` holds it rounded to a whole voxel, because it
can hold nothing else. A caller
who re-reads that file with `OriginSource::NXSTART` therefore gets the position
half a voxel out, by their own instruction. That is the documented meaning of
the parameter rather than a defect, but it does mean the round trip closes
under the default and not under both settings.

**What the `ORIGIN` round trip does cost is float32.** `ORIGIN` is a float32
record, so a node 0 that is not float32-representable returns quantized.
Measured over five placements whose node 0 runs from the origin out to 4039 A,
four of the five come back bit-exact on all three axes; the fifth is off by
1.34e-7 relative, which is 2.26 half-ulp32, on the axis whose node 0 sits at
28 A. Across those five the residual does not grow with distance — the largest
placement is bit-exact and the only nonzero residual sits at 28 A — which is
what a representability effect looks like rather than a scaling one.
`NearlyEqual` (`src/Grid.cpp:266`) is relative with a unit floor, so a 1e-6
tolerance clears the worst of the five by a factor of 7. §4's verify compares
node 0 at that tolerance rather than exactly.

**`OEWriteGrid` dispatches on the file extension, and an extension it does not
know aborts the process.** Because §4 writes to a temporary file rather than to
`path`, that temporary's *name* is part of the design and not an implementation
detail. `OEGetGridFileType` maps `ccp4`, `mrc` and `map` to type 3, CCP4, and
maps `tmp`, `part` and the empty extension to 0, `UNDEFINED`. It wants the
extension without its dot: `.ccp4`, `.mrc` and `.map` all return `UNDEFINED`,
so an implementer who forgets to strip the separator rejects exactly the paths
this feature exists for.
Handing `OEWriteGrid` a path whose extension resolves to `UNDEFINED` does not
return `false`. On the three names tried — `ext_suffix.ccp4.tmp`,
`ext_replaced.tmp` and `ext_none` — OpenEye printed `Fatal: Error: UNDEFINED is
not a writeable grid file format` and the process exited 1. In each of the
three the process died instead of throwing, so there was nothing for a
`GridError` to wrap and nothing a `try` could have contained. Guarding this is
the caller's job, before the call.

`OEIsWriteableGrid(filename)` answers the same question without writing
anything, and agreed with the write outcome on all five names tried: true for
`ext_dest.ccp4` and `.ext_hidden-1234.ccp4`, false for the three that aborted.
That makes it a usable pre-check on the caller's destination as well as a rule
for the temporary.

Keeping the destination's extension on the temporary changes nothing about the
bytes written. A hidden sibling `.ext_hidden-1234.ccp4` produced a file
byte-identical to the same grid written straight to `ext_dest.ccp4` — 241124
bytes, `MAP ` at word 53. The alternative is the explicit-format overload
`OEWriteGrid(oeostream&, grid, OEGridFileType_CCP4)`, which does write over a
`.tmp` name but not the same bytes: across three runs, header words 35 to 37 —
inside the `EXTRA` block, which the path route fills with spaces — came back
`0x0873be40 / 1 / 0x019cef08`, then `0x07d5bfc0 / 1 / 0x01052f08`, then
`0x0a093fc0 / 1 / 0x033aaf08`. Two of those three words took a different value
in each of the three runs, which is uninitialized memory reaching a file. The
payload past byte 1024 was identical in all three. §4 takes the path route and
keeps the extension.

### 2.5 Repositioning the carrier

`read_map` must move a grid whose `ORIGIN` the reader dropped. Enumerating the
carrier's mutators gives sixteen `Set*` methods, of which `SetMid` is the only
one that repositions — `SetDim`, `SetSpacing` and `SetUnitCell` change the
sampling instead. So `SetMid` is the move, and a move must not be a resample.
On the EM map, shifting the midpoint by `ORIGIN - corner`:

- dim, cell edges, cell angles and space group all unchanged;
- mid (49.5285, 45.0765, 35.0595) -> (195.3535, 157.9015, 155.5765);
- first node (0, 0, 0) -> (145.825, 112.825, 120.517), exactly the file's `ORIGIN`;
- payload of 472320 voxels **untouched**;
- `grid_contains` at (1, 1, 1) goes True -> False and at `ORIGIN + 1` goes
  False -> True.

Both containment answers flip, so the probe would have reported a failed move
had one occurred. It is a move.

**The shift is angle-independent.** `ORIGIN` is defined in Cartesian angstroms
and `SetMid` takes Cartesian coordinates, but every fixture is orthorhombic, so
that was an assumption until measured. On four synthetic cells at 20 A edges —
(90, 90, 90), (90, 104, 90), (71, 84, 116) and (90, 90, 120) — a `SetMid` of
(1.25, -2.5, 0.75) moves node 0 by exactly that vector in all four, with the
triclinic case starting from a first node of (-3.33079, -6.56002, -4.52308)
rather than a symmetric corner.

**But `get_grid_params` rejects three of those four.** It raises `CellError`
("requires axis-aligned sampling") on every non-90 cell — the library's
existing contract, not something this phase introduces. So `read_map` reads the
grid's current position with `ElementToSpatialCoord(0)`, a carrier call that
answers on all four, rather than through `get_grid_params`. This costs nothing
and it keeps `read_map` usable on a map whose symmetry text is all the caller
wants; the axis-aligned requirement still bites at the point of use, where it
already did.

### 2.6 Carrier and boundary facts the design depends on

- **`OESkewGrid` has a working copy constructor.** `oegrid.OESkewGrid(other)`
  copies the payload identically, and mutating the copy leaves the original
  untouched. `write_map` takes a const reference and must set a space group
  when the caller's grid has none, so it needs this.
- **`OEGridSameGeometry` is absent from `openeye.oegrid`** in 2026.1.0 —
  attribute access raises. C++ reaches it through `OESystem`.
- **`OESystem::OEAddGrid`, `OESubtractGrid`, `OEMultiplyGrid`, `OEDivideGrid`**
  (in `oegrid/grid_functions.tpp`) are templates generic over grid type, so
  they accept the skew carrier from C++. Each calls `OEGridSameGeometry` and,
  on mismatch, `OEThrow.Warning("Can not add grids of different dimensions")`
  then returns false.
- **`combine_maps` accepts out-of-range enum values silently.**
  `combine_maps(g, h, 47)` and `combine_maps(g, h, -1)` both succeed and return
  a grid of all zeros: the C++ `switch` matches no case, the accumulator keeps
  its `0.0f` initializer, and nothing raises. `2**31` is caught, but by SWIG's
  own overflow check rather than by anything the library does.
- **The `OESkewGrid*` out-typemap consumes its argument.**
  `_maptitude_wrap_as_oe_skew_grid` (`swig/maptitude.i:292`) copy-assigns into
  a fresh Python `OESkewGrid` and `delete`s the C++ grid on every exit path —
  each error path, and the success path at `:427`. It therefore cannot back a
  SWIG-generated struct member getter: a second attribute access would be a
  use-after-free. §3.2 avoids this.

---

## 3. The read path

### 3.1 C++ surface

```cpp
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
```

Steps:

1. `OEReadGrid` into an `OESkewGrid`. A false return is `GridError`.
2. Parse the 1024-byte header directly for `NxSTART` (5-7), `NSYMBT` (24),
   `ORIGIN` (50-52) and `MACHST` (54).
3. Resolve the origin. **No spacing, node count or axis permutation is
   recomputed here.** §2.1 measures that the reader has already applied
   `NxSTART * (cell/NX)` through the `MAPC/MAPR/MAPS` permutation, so the grid
   arrives correctly placed for every file whose `ORIGIN` is zero — which is
   four of the five fixtures. The only correction is the discarded `ORIGIN`:
   - `ORIGIN` zero: nothing to do, whatever `NxSTART` says.
   - `ORIGIN` nonzero and `NxSTART` zero: shift so node 0 sits at `ORIGIN`.
   - both nonzero: `tiebreak` decides. `ORIGIN_RECORD` shifts as above;
     `NXSTART` leaves the reader's placement alone.

   The shift is `ORIGIN - ElementToSpatialCoord(0)`, applied by adding it to
   `GetMid()`. §2.5 establishes that this is a move rather than a resample, and
   that it is exact on non-orthorhombic cells too.
4. Extract the symmetry block. `NSYMBT` must be a non-negative multiple of 80
   or the header is malformed — `GridError`. Split the block into 80-byte
   records, strip each, drop the empties, and join with `\n`. §2.1 measures why
   the join is required: `parse_symops` is newline-delimited and rejects the
   raw block outright.
5. Validate the assembled text by calling `parse_symops` on it and discarding
   the result. An empty block yields `""`, which parses to zero operators
   without raising. Anything else that does not parse propagates `SymOpError`
   — including a binary extended header sharing the `NSYMBT` field, whose bytes
   do not form triplets. This is validation by the parser the library already
   has, rather than a second private notion of a valid symop, and it is the
   whole of what "rejected" means here.

`MACHST` is parsed so that a big-endian file is recognized rather than read as
garbage. Whether `OEReadGrid` accepts such a file at all is measured during
implementation, not assumed; see §9.

### 3.2 Python surface

`MapFile` is not declared to SWIG. Per §2.6 the existing `OESkewGrid*`
out-typemap destroys its argument, so a generated member getter on a
pointer-holding struct would be unsafe on a second access.

Instead, `%typemap(out) Maptitude::MapFile` builds a 2-tuple `(grid, symops)`
in one pass, and a `%pythoncode` wrapper — the idiom already used for
`wrap_and_pad_grid` at `swig/maptitude.i:1118` and `:1444` — presents it as a
named result so Python callers write `result.grid` and `result.symops`.

---

## 4. The write path

```cpp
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

1. Validate `path` and `symops` before touching the filesystem, so a bad call
   fails without leaving a partial file. The grid itself is only judged by the
   verify in step 5, which needs a written file to judge.
   - `symops` through `parse_symops`. Empty is valid and means no block.
   - `path` through `OEIsWriteableGrid`, which takes the whole filename and
     reads the extension off it — not `OEGetGridFileType`, which wants a bare
     extension and answers `UNDEFINED` for a dotted one (§2.4). §2.4 measures
     that `OEWriteGrid` on an extension OpenEye does not recognize aborts the
     process rather than returning `false`, so this check is the only thing
     between `write_map("density.dat", grid)` and a killed caller — once
     `OEWriteGrid` has the path there is nothing left to catch. A rejected
     extension is a `GridError` naming it.
2. Copy the grid (§2.6) and set space group 1 when `HasSpaceGroup()` is false.
   §2.3 shows an unset space group is what makes `OEWriteGrid` double the cell
   and regrid.
3. `OEWriteGrid` to a temporary sibling of `path` that keeps `path`'s
   extension — `.<stem>-<unique>.<ext>` in the same directory. Same directory,
   so the rename in step 6 stays within one filesystem, where POSIX `rename` is
   atomic. Same extension, because §2.4 measures that the format dispatch reads
   the name it is handed and not the caller's destination: a temporary named
   `.tmp` or `.ccp4.tmp` is the aborting case, and step 1's check on `path`
   would not have covered it. The leading dot keeps a transient file from
   showing up in a directory listing or a glob. Steps 3 to 5 never touch `path`
   itself.
4. Patch the temporary file's header in place. Two records, neither derived
   from a node-count convention:
   - `NSYMBT` (word 24) and the symop block spliced at offset 1024. The
     inverse of §3.1 step 4: split `symops` on newlines, strip, pad each record
     with spaces to exactly 80 bytes, concatenate with no separator, and set
     `NSYMBT` to 80 times the record count. §2.1 measures that this is the
     on-disk shape the real assets use.
   - `ORIGIN` (words 50-52) <- node 0's position, when nonzero.

   **`NX/NY/NZ` is not patched.** §2.4 measures the `dim - 1` patch an earlier
   draft specified here as a no-op on both whole-cell grids and a silent
   corruption on the sub-box, where it preserves dim, cell and voxel count
   while moving the spacing and the grid's position. What `OEWriteGrid` emits
   is correct wherever it is correct at all, and is left alone.
5. Verify: re-read the temporary file and compare dimensions, cell, **per-axis
   spacing, node 0** and every voxel; re-parse the header separately for
   `ORIGIN` and the symop block, since `OEReadGrid` discards both. Any
   difference is a `GridError` naming what differed.

   Spacing and node 0 are in this list because §2.4 measures a write that
   matches on dimensions, cell and every voxel while being wrong in both. A
   verify limited to the first three quantities passes that file.

   Voxel counts and dimensions compare exactly. Cell, spacing and node 0
   compare through `NearlyEqual` at 1e-6, the tolerance §2.4 measures the
   `ORIGIN` record's float32 quantization to sit a factor of 7 inside. An exact
   comparison here would refuse grids this path writes correctly.
6. Rename the temporary file onto `path`. This is the only step that modifies
   the destination, and it runs only after step 5 has passed, so a grid that
   fails verification leaves `path` exactly as it was — a pre-existing valid
   map is not destroyed by a failed write of a different grid. On any failure
   in steps 3 to 5, and on a failed rename, delete the temporary file before
   raising, so a refusal leaves nothing behind. A failed rename is itself a
   `GridError`: the verification passed but the result never reached the
   caller's path, and reporting success would be a lie.

**What this writes, and what it refuses.** Every grid read from a file
round-trips through this path, on all five fixtures — §2.4 tabulates each — as
does `fc_density` output on the three crystallographic ones. The one measured
input it refuses is `wrap_and_pad_grid` output, on all three fixtures it was
measured against, for the single reason §2.4 sets out: its declared cell forces
`NX == NC`, which trips the `dim = NC + 1` branch and inflates the node count.
Nothing else about the box obstructs the write — cell, spacing and node 0 all
survive it. That is still a real limit on the feature: the padded box around a
ligand is a natural thing to want to inspect, and this function will not
produce one. The alternative is a `write_map` that emits a sub-box file whose
sampling silently disagrees with the grid in memory, which is worse. §9 records
the extension that would lift the limit.

**There is no integer-`NCSTART` restriction.** An earlier draft of this section
refused any grid whose node 0 was not a whole number of spacings. §2.4
re-measures that through this path and reverses it: the `ORIGIN` patch in step 4
carries the position to float32 and `read_map` prefers `ORIGIN` over `NxSTART`,
so `NCSTART`'s rounding to a whole voxel is overwritten on the way back in. The
ordinary
case that restriction would have caught — a grid centered on the origin with an
even dimension — was built and measured through this path, and writes and
verifies.

**The round trip is closed under `read_map`, not under `OEReadGrid`.** §2.1
measures that the bare reader never consults `ORIGIN`, so a map written with a
nonzero `ORIGIN` and re-read with `OEReadGrid` lands at the wrong place by
construction — that is the defect this phase exists to fix, not a regression it
introduces. The verify step therefore compares against a `read_map` re-read for
position, and against the raw header for the records `read_map` itself
normalizes. §6's round-trip tests assert the same closure.

Setting space group 1 is visible in the output: an EM map written from a grid
with no space group lands with `ISPG` 1 rather than 0. Measured directly:
`SetSpaceGroup(1)` writes `ISPG` 1 and reads back as `GetSpaceGroup() == 1`, so
the default is a value the round trip preserves rather than a value that
mutates again on the next pass. That is the cost of a faithful payload and it
is worth paying.

---

## 5. Consolidation

**5.1 Retire the Python loaders.** `benchmarks/helpers.py`'s `load_mrc_grid`
(:79), `extract_ccp4_symops` (:126) and `load_ccp4_grid` (:155) collapse onto
`read_map`. `load_ccp4_grid` also reads the cell from header offset 40 and
`NSYMBT` from offset 92 by hand; the carrier holds the cell, so that goes too.
Everything else in `helpers.py` stays: `ASSET_DIR`, `RESOLUTIONS`,
`PUBLISHED_RSCC_RSR`, `MAPQ_QSCORES`, `load_mol`, `ligand_mask`, `bench`, and
`wrap_and_pad` (:185) — already a two-line tuple-to-three-argument adapter
carrying a comment about why it must not grow a second implementation.

Four call sites update, and they are the complete set (`git grep` over `tests/`
and `benchmarks/` for `helpers` imports):

| site | imports being retired |
|---|---|
| `benchmarks/bench_accuracy.py:23` | `load_mrc_grid`, `load_ccp4_grid` |
| `benchmarks/bench_fc_density.py:16` | `load_ccp4_grid` |
| `benchmarks/bench_scoring.py:20` | `load_mrc_grid`, `load_ccp4_grid` |
| `tests/python/test_validation.py:129` | `load_ccp4_grid`, `load_mrc_grid` |

`tests/python/conftest.py:8-15` puts `benchmarks/` on `sys.path` so tests can
import the loaders from the benchmark suite. `test_validation.py:129` is the
only test that imports `helpers` at all, and it imports exactly the two
loaders being retired — so once that line moves to `read_map`, no test depends
on the inversion and it deletes. The benchmarks import `helpers` as a sibling
module and are unaffected by removing it from the test path.

**5.2 Range-check scoped enums at the SWIG boundary,** over `Maptitude::MapOp`
and the new `OriginSource`. §2.6 measures the current behavior: an
out-of-range op returns an all-zero grid with no error.

**5.3 Not done, and why.** Two items the phase originally scoped are dropped
after measurement, recorded here so the decision is not silently re-litigated:

- *Contracting `combine_maps` onto OpenEye's grid arithmetic.* The templates do
  accept the carrier (§2.6), but `MapOp` is `{ADD, SUBTRACT, MIN, MAX}` and
  OpenEye has no MIN or MAX. Contracting covers two of four operations and
  leaves the float32 loop for the other two, replacing one switch with two
  mechanisms. `combine_maps` already guards with `same_grid_geometry` and
  throws `GridError`, which is stronger than warn-and-return-false.
- *Silencing the OpenEye warning on geometry mismatch.* That warning is emitted
  by the four functions above and reached only by calling one of them. `git
  grep` over the tree finds no call to any: the only matches are doc-comment
  references at `Grid.h:278`, `GridOps.h:64` and `GridOps.h:86`. No call site,
  no warning — and with the contraction dropped, none is added. There is
  nothing to silence.

---

## 6. Testing

**Tier 1, analytic.** Build a grid in process, `write_map`, `read_map`, and
assert identity of dim, cell edges, cell angles, symops and payload. No asset
required.

Node 0 needs no special placement. `SetMid(0, 0, 0)` with an even dim puts it
on a half integer, which §2.4 measures to round trip through the `ORIGIN`
patch, so the dimensions can be chosen for what the test is actually about.
Position is compared at 1e-6 relative rather than exactly, per §4 step 5.

The space group needs **two** tests, because identity holds only for an input
that has one:

- *Input carries a space group.* Round trip preserves it exactly. Measured:
  `SetSpaceGroup(1)` writes `ISPG` 1 and reads back 1; the assets carry 96, 98
  and 146 and read back the same.
- *Input carries none.* §4 defaults to P1, so the round trip yields
  `HasSpaceGroup() == true` and `GetSpaceGroup() == 1` — deliberately not
  identity. Asserting identity here would contradict §4 and fail.

**Tier 2, pins.** The §2.1 table becomes the read pin: for each of the **five**
fixtures, dim, cell edges, cell angles, spacing, space group, symop count, the
first two symop records, and the resolved origin. Every value is measured, so
the pin re-asserts measurements rather than derivations.

`tests/data/test_map.ccp4` is load-bearing among these and not
interchangeable with the others. It is the only fixture with `NC != NX` and the
only one with a nonzero `NxSTART`, so it is the only one that fails if spacing
regresses to `cell/(dim-1)` or if the node-count rule loses its second branch.
The four `mapq` assets pass under either formula. `tests/cpp/test_grid_io.cpp:41-43`
already pins its 0.5 spacing; the new pins extend that rather than restate it.

The permuted axis order and the `ORIGIN`/`NxSTART` combinations in §2.1 were
measured on synthetic header variants. Those variants are cheap to rebuild in
a test — rewrite named header words of `test_map.ccp4` into a temporary file —
and each measurement §3.1 depends on becomes a pin built that way, rather than
a number that lives only in this document.

**Write round trips.** Each case asserts a bit-exact payload, a preserved node
count, **and preserved per-axis spacing and node 0**. The last two are the
point: §2.4 measures a write that passes the first two while being wrong in
both, so a write test that omits them cannot fail on the defect this section
exists to catch.

- *All five fixtures read via `read_map`*, matching §2.4's table. The EM case
  also asserts `ORIGIN` in the written header, and is the only fixture whose
  node 0 exercises the `ORIGIN` patch at all.
- *`fc_density` output* on the three crystallographic assets.
- *A grid whose node 0 is a half-integer number of spacings*, built in process
  per §2.4's three-grid measurement, asserts a **round trip** — the position
  survives even though `NCSTART` cannot encode it. This is the regression test
  for the refusal §2.4 removed: if the `ORIGIN` patch or `read_map`'s
  preference for `ORIGIN` ever regresses, this grid lands half a voxel out and
  this test is what catches it. Asserting a refusal here would restore a
  restriction the measurement retired.
- *A `wrap_and_pad_grid` sub-box* asserts the **refusal**: `write_map` raises
  `GridError` naming the quantity that differed, which §2.4 measures to be the
  node count and the voxel count. Asserting a round trip here would contradict
  §4 and fail.
- *A failed write leaves the destination alone.* Write a valid map, then call
  `write_map` on the same path with a sub-box, and assert both that it raises
  and that the original file still reads back unchanged — §4 step 6's whole
  purpose, and not otherwise covered by any case above.
- *Both writable extensions.* One fixture to a `.ccp4` destination and the same
  fixture to a `.mrc` one, asserting the same round trip on each. §2.4 measures
  both extensions dispatching to the same CCP4 writer, so this is not a format
  test — it is what shows §4 step 3's temporary carrying the extension it was
  given rather than a hardcoded `.ccp4`, which the single-extension cases above
  cannot distinguish.

**Tier 3, metric equivalence.** The Python suite currently loads maps through
`helpers.py`. Pin RSCC, RSR and Q on one asset across the swap to `read_map`,
so the loader change is shown not to move scores. This is what makes §5.1 safe
to land.

**The verify branch does have an end-to-end test, on one quantity.** An earlier
draft recorded that no known input reached the throw; dropping the `NX` patch
changed that, and the `wrap_and_pad_grid` sub-box now fails verification on the
node and voxel counts. So the throw is exercised for real. What is still
untested end-to-end is the rest of the comparison — cell, per-axis spacing,
node 0 and the payload — because no measured input fails on those. Those stay
tested as a seam: an internal predicate a C++ test calls directly with two
deliberately different grids, one pair per quantity. The split is recorded
rather than papered over by letting the one live case stand for the whole
branch.

**Errors.** `GridError` for a missing path, for a truncated or unparseable
file, and for an `NSYMBT` that is not a multiple of 80. `SymOpError` for a
symmetry block that does not parse — pinned with each malformed shape §2.1
measured: a non-triplet, a 2-component record, a 4-component record, and a bad
coefficient. An empty block is not an error and yields zero operators.

On the write side, `GridError` for a destination extension OpenEye does not
write — `.dat`, and a path with no extension at all — asserting both the raise
and that nothing appeared at the destination. This case has to be got right
rather than merely covered: §2.4 measures the unguarded call to be a process
abort, so if §4 step 1's check is missing or wrong, this test does not fail,
it takes the whole test binary down.

---

## 7. Sequencing

1. `include/maptitude/MapIO.h`, `src/MapIO.cpp`: the read path, with C++ tests.
2. SWIG exposure with the tuple typemap and the Python wrapper; the five-fixture
   read pins.
3. The write path: extension check, copy, space group default, temporary file
   under the destination's extension, symop and `ORIGIN` patch, verify, atomic
   rename; write tests, including the refusal on `wrap_and_pad_grid` output,
   the destination-untouched case, and the unwritable-extension case. Land the
   extension check with the first `OEWriteGrid` call rather than after it — an
   unguarded call on a bad extension aborts the process (§2.4), which is a
   worse thing to have transiently in the tree than a missing feature.
4. Retire the `helpers.py` loaders, delete the `conftest.py` inversion, add the
   metric-equivalence pin.
5. The scoped-enum range typemap.
6. CHANGELOG and a minor version bump.

Each step leaves both suites green.

---

## 8. Compatibility

Pre-1.0, free rein. Three behavior changes, each deliberate:

- **EM density moves.** `read_map` places it where the file's `ORIGIN` says it
  belongs, 145 A from where the bare reader puts it on the one EM asset. Any
  score computed against an EM map's absolute position changes. This is the
  point of the phase.
- **A malformed symmetry block now raises.** `SymOpError` where the block was
  previously not read at all. Raising on input that was silently ignored is in
  budget.
- **A map that cannot be written faithfully raises** rather than leaving a
  wrong file on disk, and leaves the destination path untouched (§4 step 6).
  The one input measured to be refused is `wrap_and_pad_grid` output (§2.4).
  `git grep` finds one map writer in the tree,
  `tests/data/make_test_map.py:55`, whose grid puts node 0 at -5.0 with spacing
  0.5 and writes a whole-cell grid, so it is unaffected; no caller loses
  working behaviour. What the refusal does cost is the padded sub-box, a
  natural thing to want on disk and not writable in this phase.

No shims, no deprecation layer, no dual code path. The breaks are recorded in
the CHANGELOG against a minor bump.

---

## 9. Risks and open questions

**A falsified formula reached an approved section of this spec.** An earlier
draft derived per-axis spacing as `cell / (dim - 1)` and carried it into §3.1.
The two formulas agree exactly when `dim - 1 == NX`, which every whole-cell map
satisfies by construction — `NC == NX` forces `dim = NC + 1`. A sub-block map
satisfies it only if its division count lands one below its sample count.
`tests/data/test_map.ccp4` (`NC` 21, `NX` 42, dim 21) does not: it is pinned at
0.5 where the formula gives 1.05. The measurement set could not have caught
this, because all four `mapq` assets have `NC == NX` and so make the two
expressions textually the same denominator. The repair was not a
corrected formula but a deleted one — §3.1 now reads the placement the reader
already computed instead of recomputing it. The general lesson is recorded
because it will recur: **a formula agreed by every fixture is untested, not
confirmed, when the fixtures cannot disagree.** §6 pins the fifth fixture
specifically to keep this discriminable.

**A second falsified patch, caught the same way and one round later.** §4
carried `NX/NY/NZ <- dim - 1` — the whole-cell branch of the node-count rule,
the same wrong assumption the read side had already been corrected for, left
standing on the write side. It survived because the measurement that approved
it compared dim, cell and payload, which are exactly the quantities §4's verify
step compared, and the patch preserves all three while corrupting spacing and
position. **A measurement that validates a verify step must not be limited to
the quantities that step compares**, or it cannot fail where the step is blind.
§4's verify now compares per-axis spacing and node 0, and §6 pins both.

**A third falsified claim, from measuring a simpler path than the one
specified.** §2.4 carried a general rule — a grid is writable only if node 0 is
an integer number of spacings — inferred from three grids put through a *bare*
`OEWriteGrid`. §4 does not specify a bare write: it patches `ORIGIN` and
verifies against a `read_map` re-read that prefers `ORIGIN` over `NxSTART`. Run
through the path the spec actually describes, all three grids are writable, and
so is the sub-box's fractional node 0. The rule was never about grids; it was
about the probe. It also propagated further than the other two falsified
claims did before being caught — into §4's refusal set, §6's Tier 1 caveat and
a §6 test asserting the wrong outcome, and §8's compatibility note.

The general form, and the reason it is worth a durable entry: **a constraint
measured on a path that omits a step the design specifies is unestablished for
the design, however solid it is for the probe.** It may still hold — but a
component's limits are not the composition's limits when a later step exists
precisely to compensate, and here the later step did. The check is cheap — run
the probe through the whole specified sequence — and it is the same check that
would have caught the `NX` patch one round earlier.

**`write_map` cannot write `wrap_and_pad_grid` output.** Measured on three
fixtures, for the single reason in §2.4 — its declared cell forces `NX == NC`
and the node count inflates. The route that would lift it:
write `NCSTART <- 0`, `ORIGIN <- node 0`, and `cell <- (dim - 1) * spacing` with
`NX <- dim - 1`. Tried on the `1d26` box, this reproduces dim and per-axis
spacing exactly, and node 0 to (22.1148, 13.8433, 1.1502) after `read_map`'s
`ORIGIN` correction — the placement is recovered in full. Its cost is the
declared cell, overwritten from (26.1604, 38.7896, 26.5633) to (25.2583,
37.8875, 25.5417): the round trip closes on sampling and position but not on
the cell.

That cost is not free, and a `git grep` for consumers of the declared cell says
where it lands. `interpolate_density_periodic` takes its cell as explicit
arguments rather than reading it off the grid, so it is unaffected. But
`same_grid_geometry` compares the declared cell edges (`src/Grid.cpp:416-418`),
and `combine_maps` guards with that predicate — so a box written this way and
read back would no longer compare same-geometry with the box still in memory,
and combining the two would raise. Whether that trade is worth making is an
owner decision. It is left out of this phase because §4 was approved on a
narrower promise, and widening the writable set is a scope change rather than a
correction.

**Axis permutation is handled by the reader, on one measurement.** All five
fixtures are `MAPC/MAPR/MAPS` (1, 2, 3), so the only evidence that OpenEye
honours a permuted order is the synthetic variant in §2.1 — but that variant
discriminates cleanly, giving the permuted placement and not the unpermuted
one. `read_map` reads `NxSTART` only to test whether it is nonzero — the same
answer under any permutation — so it performs no order-dependent index
arithmetic. What remains unmeasured is the **write** side. §4 patches `NSYMBT`,
the symop block and `ORIGIN`; it leaves `NC/NX/MAPC` exactly as `OEWriteGrid`
emitted them, so the axis order in a written file is OpenEye's and not this
design's. The MRC2000 convention puts `ORIGIN` in crystal `X/Y/Z` order
independent of `MAPC/MAPR/MAPS`, and node 0 comes off the carrier in that same
order, so on that reading the patch has no permutation to get wrong — but that
is a reading of the format, not a measurement, and no measured input makes
`OEWriteGrid` emit a permuted header, so nothing has exercised it either way.
Implementation pins a permuted round trip or, failing that, records the gap.

**The committed `test_map.ccp4` does not match its generator.** The file
carries `ISPG` 146 while `tests/data/make_test_map.py:50` calls
`SetSpaceGroup(1)`, which is measured to write `ISPG` 1. The fixture predates
the generator's current form. Treat it as committed data for this phase: pin
its 146 and do not regenerate it, or the space-group pins move underneath the
tests that read them.

**Endianness is designed but unmeasured.** `MACHST` handling is specified in
§3.1 but no big-endian asset exists. Implementation synthesizes a big-endian
copy of `1d26` and measures what `OEReadGrid` does with it; whichever way it
comes out — a correct read, or `GridError` — is what gets pinned. The plan
must not assume the answer.

**The `n - 1` convention holds for whole-cell maps only.** §2.1 measures both
branches: `dim = NC + 1` when `NC == NX`, `dim = NC` otherwise. An earlier draft
of this entry claimed that writing `NX <- dim - 1` was self-consistent — that
the file re-read to the node count and spacing it was written with. §2.4
falsifies that: on the sub-box it re-reads to the node count but to a spacing
3.6% larger, 1.24 A from where the grid sat. The patch is gone and the entry
stands only as the read-side rule.

Sub-block structure does survive a `write_map` cycle where the input has it on
disk: `tests/data/test_map.ccp4` (`NC` 21, `NX` 42) round-trips unpatched,
because `OEWriteGrid` re-emits its `NX` 42 rather than deriving one. What is
unwritable is a sub-block grid built in memory, which is a different case and
covered above.

**`write_map`'s space-group default changes EM output** from `ISPG` 0 to 1.
Intended, per §4, and the alternative is a doubled cell and a regridded
payload.
