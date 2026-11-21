# Maptitude Skew-Grid Carrier — Design

**Status:** draft, pending Codex spec gate and owner approval
**Phase position:** inserted ahead of the map I/O phase. The map I/O spec
(`2026-08-28-maptitude-map-io-design.md`) is shelved and will be rewritten
against the carrier this phase establishes.
**Predecessor:** `2026-08-20-maptitude-p1-design.md` (complete, merged, v0.3.0)

---

## 1. Scope

### 1.1 The defect

Maptitude carries electron density in `OESystem::OEScalarGrid`. That class
holds one scalar spacing for all three axes. Crystallographic maps routinely
sample the three cell edges at different intervals, so the carrier cannot
represent them. Measured across every committed asset:

| asset | file dims | file spacing per axis | OEScalarGrid dims | OEScalarGrid spacing | faithful |
|---|---|---|---|---|---|
| `1d26_2fofc.ccp4` | 48, 48, 24 | 0.9021 / 0.9021 / 1.0217 | 49, 49, 28 | 0.9021 | no |
| `340d_2fofc.ccp4` | 60, 60, 36 | 0.7197 / 0.7197 / 0.6978 | 62, 62, 37 | 0.6978 | no |
| `3q9g_2fofc.ccp4` | 36, 36, 60 | 0.9130 / 0.9130 / 0.9235 | 37, 37, 61 | 0.9130 | no |
| `390_emd_30342_A_z4.mrc` | 89, 81, 63 | 1.1130 isotropic | 90, 82, 64 | 1.1130 | spacing yes; `ORIGIN` dropped |
| `tests/data/test_map.ccp4` | 21, 21, 21 | 0.5 isotropic | 21, 21, 21 | 0.5 | yes, bit-exact |

OpenEye resolves the conflict by resampling onto the minimum axis spacing. The
grid maptitude scores is therefore not the grid on disk.

`390_emd_30342_A_z4.mrc` is isotropic and still misplaced, by a second route:
its MRC `ORIGIN` record — (145.825, 112.825, 120.517) — is ignored outright,
and node 0 lands at the coordinate origin instead (measured 3e-14, 1e-14, 0.0;
box min -0.5565 on each axis). Its dims also grow 89,81,63 → 90,82,64 because
OpenEye appends a closing plane, but that plane is a byte copy of plane 0 and
manufactures no interior value — a reader convention rather than a corruption.
Both are reader behaviour, unchanged by this phase (§1.3) and pinned as known
gaps by §4.5. Anisotropy is the defect this phase fixes; this asset is here to
keep the other two visible.

Two distinct errors follow from the spacing collapse:

1. **Resampling.** Values are interpolated onto a lattice the experiment never
   produced. On an anisotropic map, every metric reads density that was
   manufactured on load. On an isotropic one — `tests/data/test_map.ccp4` —
   nothing is manufactured, which is what makes it usable as the control in
   §4.2.
2. **Mispositioning.** Because one spacing is applied to all axes, node
   positions along the coarser axes drift progressively from where the file
   places them.

`OESystem::OESkewGrid` carries per-axis sampling, the unit cell, and the space
group. It is faithful on all four real assets: `dims - 1` equals the file's
`MX, MY, MZ` exactly, `GetSpaceGroup()` matches `ISPG`, and the payload is
bit-identical on the shared block. The isotropic control is unchanged under
either carrier.

This phase changes the carrier. It rewrites no metric's algorithm. The
Q-score radial step (§5.3) — which of three spacings feeds it — is the only
*parameter-selection* change the carrier forces.

It is not the only deliberate change that moves a score. An earlier draft said
it was, which is the repository's recurring defect: a clause quantifying over
more cases than it is true of. Four further corrections ship with this phase,
each deliberate, each named where it is decided, and each repinned under §4.6.
**Two of the four are additionally attributed by §4.2's shell-occupancy
probe** — the narrowed domain and the closed far face, which are the two the
probe's buckets distinguish (§4.2, §4.6). The FFT sampling origin and the
per-axis sampling counts are not probe-attributable; they are attributed by
what changed, since each moves `DensityCalculator::Calculate`'s output
wholesale rather than at particular sampled points:

- The in-grid domain narrows at the six `src/Metric.cpp` prechecks, because
  `grid_contains` is a true fractional-index test where bounding-box
  `IsInGrid` was not (§2.6.2).
- `interpolate_density` returns data on the closed far face where OpenEye
  returned the caller's default (§3.2, §3.4).
- `DensityCalculator::Calculate`'s FFT sampling origin moves by half a
  spacing (§2.6.1).
- `DensityCalculator`'s FFT sampling counts are derived per axis (§5.3).
  `n_i = round(edge_i / spacing_i)` reproduces the CCP4 header's `MX, MY, MZ`
  on all three probed assets, where the scalar path was wrong by 3 on `1d26`
  and by 2 on `340d`. On the isotropic control the derived spacing is bitwise
  identical to `GetSpacing()`, so the counts there do not move (§4.2).

Two further deliberate changes move a *pin* without moving a metric, because
both sit on paths `src/Metric.cpp` and `src/DensityCalculator.cpp` never
reach. They are listed here anyway: a pin that moves for an unlisted reason is
a pin nobody can attribute.

- `wrap_and_pad_grid`'s padding decision moves both edges up by half a
  spacing (§2.6.1, exit criterion 10); its pins live in
  `tests/cpp/test_grid_ops.cpp`.
- `interpolate_density_periodic`'s wrap origin moves from the bounding-box
  edge to the node origin (§3.3); nine `tests/cpp/test_grid_ops.cpp` call
  sites exercise it.

What the phase does *not* do is change a formula. Two things move numbers:
the carrier switch itself — on an anisotropic asset every metric moves,
because the density being scored stops being resampled onto one spacing — and
the seven deliberate corrections above (the Q-score step, the four that move
metrics, the two that move only pins). §4.6 requires each regenerated pin to
name which.

### 1.2 In scope

- `OESkewGrid` replaces `OEScalarGrid` throughout the C++ API, the SWIG
  bindings, and the Python surface.
- `GridParams` becomes per-axis.
- Maptitude owns trilinear interpolation, because no OpenEye interpolation
  entry point accepts an `OESkewGrid`.
- Characterization pins are regenerated, behind controls that distinguish a
  corrected number from a broken one.

### 1.3 Out of scope

- **Non-orthorhombic cells remain rejected.** P1 Task 9 established that
  rejection and this phase preserves it. The consequence is load-bearing:
  with orthogonal axes the inverse coordinate map is three independent
  divisions, so no matrix inversion enters the codebase.
- `read_map` / `write_map`. That is the following phase.
- Metric algorithm changes, including F7 (RSCC throws on
  `AtomRadius::ADAPTIVE`), which stays deferred to the correctness phase.
- Symmetry-record handling on write.

---

## 2. Carrier and geometry model

### 2.1 The carrier

Every maptitude signature currently naming `OESystem::OEScalarGrid` names
`OESystem::OESkewGrid` instead. There is no dual path, no adapter, and no
deprecation shim; the compatibility budget for this phase is the pre-1.0 free
rein already granted.

The relevant `OESkewGrid` surface
(`$OE_DIR/include/oegrid/api/oegrid/skewgrid.h`):

```cpp
OESkewGrid(const OEScalarGrid &g);
OESkewGrid(const OESkewGrid &rhs);
OESkewGrid &operator=(const OESkewGrid &rhs);
const float *GetValues() const;
      float *GetValues();
bool  SetValues(const float *values, unsigned int length);
bool  SetUnitCell(float A, float B, float C, float alpha, float beta, float gamma,
                  unsigned int nx, unsigned int ny, unsigned int nz);
bool  GetUnitCell(float &A, float &B, float &C,
                  float &alpha, float &beta, float &gamma) const;
bool         SetSpaceGroup(unsigned int group);
unsigned int GetSpaceGroup() const;
bool  SetSpacing(float spacing);   float GetSpacing() const;
bool  SetMid(float midx, float midy, float midz);
float GetXMid() const;  // GetYMid, GetZMid
bool  SetDim(unsigned int xdim, unsigned int ydim, unsigned int zdim);
unsigned int GetXDim() const;  // GetYDim, GetZDim
unsigned int GetSize() const;
bool  ElementToSpatialCoord(unsigned int el, float &x, float &y, float &z) const;
bool  ElementToGridIdx(unsigned int el, unsigned int &ix, unsigned int &iy, unsigned int &iz) const;
const OEFixedGrid<float>& AsRegularGrid() const;
```

Five absences drive the rest of this document. Each was confirmed against
`skewgrid.h:29-122`, and each is inventoried with its full call-site list in
§2.6 — the switch does not compile until every one is replaced.

- **No `GetXMin` / `GetXMax` family.** 15 calls in 5 logical sites (§2.6.1).
- **No `IsInGrid`.** 8 call sites (§2.6.2).
- **No `operator[]`.** 17 access lines carrying 19 subscript expressions;
  values are reached through `GetValues()` (§2.6.3).
- **No inverse coordinate map** (spatial coordinate back to fractional index).
- **No interpolation entry point** that accepts an `OESkewGrid`.

Two further absences shape narrower decisions: there is no `GridIdxToElement`,
so §3.2 computes the flat index itself, and there is no getter for the
sampling counts `SetUnitCell` accepts, which is what forces §5.3's per-axis
count derivation.

`GetSpacing()` exists on `OESkewGrid` but returns a single scalar and hides
the anisotropy — measured 0.9021 for `1d26`, whose true z spacing is 1.0217.
On `340d` it returns 0.6978, which is the *z* spacing, while x and y are
0.7197: the scalar is not even a consistent choice of axis. **Maptitude must
not call it.** A grep for `GetSpacing()` in `src/` is part of the phase's exit
criteria.

That grep is necessary but not sufficient, because one scalar-spacing
dependency is reached indirectly. `OESystem::OEGridSameGeometry`
(`oesystem/api/oesystem/grid_util.h:112-125`) is a template that compares dims,
midpoints, and scalar `GetSpacing()`. It compiles for `OESkewGrid` and returns
a wrong answer: two skew grids differing only in per-axis spacing compare
equal. It has three call sites — `src/GridOps.cpp:41`, `src/GridOps.cpp:78`,
and, least obviously, the post-copy validation inside the SWIG return-type
helper at `swig/maptitude.i:368`, which is the check P1 Task 14 added to catch
a silently failed copy. All three are replaced by a maptitude-owned
equality helper:

```cpp
/// True when two grids describe the same sampling of the same region:
/// equal dims, per-axis spacing and node origin within `tol` Angstroms, and
/// equal unit-cell presence and parameters.
bool same_grid_geometry(const OESystem::OESkewGrid& lhs,
                        const OESystem::OESkewGrid& rhs,
                        double tol = 1e-6);
```

Both operands go through `get_grid_params`, so a non-orthorhombic or
degenerate grid is rejected here on the same terms as everywhere else (§2.2).
**`same_grid_geometry` therefore throws**, where the `OEGridSameGeometry` it
replaces returns `false`. That is the right contract for library code — a grid
that cannot be described is not a grid that compares unequal — but it is a
trap for one caller: the SWIG post-copy validation, which runs outside a
handler today and would abort the interpreter. §2.7 step 5 carries the
consequence.

`AsRegularGrid()` is a trap and must not be used as an escape hatch. On
`1d26` it preserves dims and values but collapses to one spacing, which means
it returns correct values at wrong coordinates — the original defect, reached
by a different route.

### 2.2 Geometry derivation

`OESkewGrid` reports positions only forward, element index to coordinate.
Maptitude derives the rest. Two facts were measured rather than assumed.

**Element linearization is x-fastest.** `ElementToGridIdx` answers directly:
element 1 is `(1,0,0)`, element `nx` is `(0,1,0)`, element `nx*ny` is
`(0,0,1)`, on all three grids probed. So `el = iz*nx*ny + iy*nx + ix`. This
matches `get_atom_grid_points` (`src/Grid.cpp:150`) and the reader test
(`tests/cpp/test_grid_io.cpp:39-59`), and contradicts the `Grid.h:43`
docstring, which is the defect and is corrected in Task 3.

**Per-axis spacing comes from an axis-pure node walk, not from the cell.**
The tempting formula `spacing_i = cell_i / (dim_i - 1)` holds for maps read
from CCP4 — where the sampled block spans the cell — and fails elsewhere. On
a constructed grid with dims 10³, cell 30/30/20, and sampling counts 30/30/16,
it yields (3.333, 3.333, 2.222) against a true (1.0, 1.0, 1.25). It must not
be used.

The derivation that held in every case measured walks one axis at a time from
element 0 to the far node on that axis:

```
step_x = 1              far_x = (n_x - 1) * step_x
step_y = n_x            far_y = (n_y - 1) * step_y
step_z = n_x * n_y      far_z = (n_z - 1) * step_z

spacing_i = (coord_i(far_i) - coord_i(0)) / (n_i - 1)
```

Averaging over `n_i - 1` intervals rather than differencing one keeps the
float noise down: on `1d26` the single-step difference gives 0.902082443 while
the walk gives 0.902083317, against a true 0.902083333.

#### `get_grid_params` rejection contract

`get_grid_params` is the single gate through which every other function in
this phase obtains geometry, so its contract is stated in full rather than
left to the implementer. The checks run in this order, and the first failure
throws — no later check runs on values an earlier one rejected.

| # | Check | Failure |
|---|---|---|
| 1 | `n_x`, `n_y`, `n_z` each `>= 2` | `GridError`: names the axis and its dimension |
| 2 | Every `ElementToSpatialCoord` call in the walk returns `true` | `GridError`: names the element index that failed |
| 3 | All coordinates returned by those calls are finite | `GridError`: names the axis and the offending coordinate |
| 4 | Off-axis leakage on each axis `<= 1e-4` Å | `CellError`: names the axis, the leaking component, and its magnitude |
| 5 | Each derived `spacing_i` is finite and `> 0.0` | `GridError`: names the axis and the derived value |

Notes on the individual checks:

- **Check 1** is the degeneracy guard: an axis with `n_i == 1` has no interval
  to measure. It runs first because checks 2-5 index nodes it would otherwise
  have to assume exist. `GridError`, not `CellError` — a one-node axis is a
  grid-shape problem, not a statement about the lattice.
- **Check 4** is the orthogonality guard, and it is the grid-space expression
  of the out-of-scope decision in §1.3: the rejection is enforced at the
  carrier boundary rather than only at `UnitCell` construction. It throws
  `CellError`, the type `RequireOrthorhombic` (`src/DensityCalculator.cpp:34-47`)
  already uses for exactly this rejection, so the Python surface reports
  non-orthorhombic input identically wherever it is detected. Measured leakage
  on the probed grids was 0 or ~1e-16 Å.
- **Check 5** exists because §2.5 divides by `spacing_i`. A grid whose nodes
  are all coincident along an axis would otherwise reach that division and
  produce infinities silently. The check is written in the P1 validation idiom
  already used across the codebase — `!std::isfinite(x) || x <= 0.0`.

The guard lives in geometry derivation, not in construction: a
default-constructed `OESkewGrid` is 1×1×1, and the SWIG return-type helper
(§2.7) legitimately creates one as an assignment destination before it holds
any geometry. Check 1 would reject that grid, and must not run until it has
been assigned to.

### 2.3 GridParams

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
```

The origin triple is the position of element 0 — the first *node*, not a
bounding-box edge. This is already what `get_grid_params` records
(`src/Grid.cpp:9-21` reads `ElementToSpatialCoord(0)`), so the field's meaning
is unchanged; only `spacing` splits into three.

The scalar `spacing` field is removed rather than retained as a minimum or a
mean. A single number that is right for isotropic grids and quietly wrong for
anisotropic ones is exactly the defect this phase exists to remove.

### 2.4 Replacing the Min/Max family

`OEScalarGrid::GetXMin()` returns the bounding-box edge, half a spacing
outside node 0. Measured on three grids, both identities are exact:

```
GetXMin() == GetXMid() - n_x * s_x / 2
elem0.x   == GetXMid() - (n_x - 1) * s_x / 2
```

Maptitude gains two free functions in `Grid.h`, both computed per axis from
`GridParams`:

```cpp
/// Cartesian position of the first node (element 0).
void grid_node_origin(const GridParams& gp, double& x, double& y, double& z);

/// Bounding-box corners, half a spacing outside the first and last nodes.
void grid_bounds(const GridParams& gp,
                 double& xmin, double& ymin, double& zmin,
                 double& xmax, double& ymax, double& zmax);
```

A third quantity is needed and already exists: the grid *centre* is
`GetXMid()` / `GetYMid()` / `GetZMid()`, which `OESkewGrid` provides directly.
Nodes are symmetric about the midpoint (`node_0 = mid - (n-1)s/2`,
`node_last = mid + (n-1)s/2`), so the node centre and the box centre coincide
and no derivation is required.

Which of the three a site wants is a decision per site, not a substitution.
Every one of the five existing sites reaches for `GetXMin()` — the box edge —
and not one of them wants it: three want the node origin, one the midpoint,
one the node bounds. §2.6.1 is the complete inventory.

### 2.5 Inverse coordinate map

Orthogonal axes make this three divisions:

```cpp
/// Fractional node index along each axis. Values outside [0, n_i - 1]
/// denote a point outside the grid.
void grid_fractional_index(const GridParams& gp,
                           double x, double y, double z,
                           double& fx, double& fy, double& fz);
```

with `fx = (x - gp.x_origin) / gp.x_spacing`, and likewise for y and z. This
is the single place the inverse map is written; §3 consumes it and nothing
else recomputes it.

### 2.6 Inventory of vanished scalar-grid APIs

The three absences of §2.1 that have call sites are enumerated here in full.
Each list is a `git grep` over `src include swig` — the shipped library — and
the switch does not compile while any entry is unconverted. The greps are
reproduced in the appendix with the same scope.

Two boundaries on that claim, because "complete" is the sort of word this
spec has already had to walk back once:

- **Test code is out of scope for these tables, and the compiler catches only
  part of it.** Widening the min-family grep to `tests/cpp` adds
  `tests/cpp/test_grid_ops.cpp:243`, which is not one of §2.6.1's five sites.
  An earlier draft said C++ test code "is migrated by compiler error, not by
  inventory" — the recurring defect once more, and §2.6.4 below measures why
  it is false. The Python test surface is a separate inventory in §2.7,
  because it fails at runtime and so cannot be found by building.
- The tables are a snapshot of `HEAD` at the time of writing. They are
  regenerated as the first step of each task that consumes them, not trusted
  as line numbers months later.

#### 2.6.1 Min-family — 15 calls, 5 logical sites

`OEScalarGrid::GetXMin()` returns the bounding-box edge, half a spacing
*below* node 0. Every current site inherited that convention, and not one of
them wanted it. No `GetXMax`-family call exists.

| site | current expression | replacement | behaviour |
|---|---|---|---|
| `src/Grid.cpp:77-79` | wrap origin `GetXMin()` | `grid_node_origin` | **changes** — §3.3 |
| `src/GridOps.cpp:140-142` | `GetXMin() + (dim-1)*sp/2`, intended as the grid centre | `GetXMid()` | **changes** — see below |
| `src/GridOps.cpp:178-183` | padding test low/high edges | node bounds — see below | **changes** — see below, exit criterion 10 |
| `src/GridOps.cpp:202-204` | wrap origin for the padded rebuild | `grid_node_origin` | **changes** — §3.3, same shift |
| `src/DensityCalculator.cpp:675-680` | FFT sampling origin `GetXMin()` | `gp.x_origin` (node origin) | **changes** — §4.2 |

All five move. That is a stronger statement than the previous draft's "two of
them," and the difference matters: the two additional movers are inside
scoring paths, which is why §4.2's invariance claim is restructured.

`src/GridOps.cpp:140-142` is an arithmetic error in shipped code, not merely a
convention change. It computes `GetXMin() + (n-1)s/2`, which with the measured
identity `GetXMin() == mid - n·s/2` equals `mid - s/2` — half a spacing below
the true centre it is named for. `GetXMid()` is exact and is what the code
meant.

`src/GridOps.cpp:178-183` is the padding decision, and it is currently
asymmetric. The low edge is `GetXMin()` (the box edge, half a spacing below
node 0) while the high edge is `GetXMin() + (n-1)s` — half a spacing below the
*last node*, a full spacing below the box max. The test therefore asks about a
region offset from any coherent notion of the grid.

**Resolution: the padding test uses node bounds**,
`[origin_i, origin_i + (n_i - 1) * spacing_i]`, not `grid_bounds`. The
question the test asks is "do I have data covering these atoms," and the
region where the grid has data is exactly the node span — which is also the
domain §3.2 defines as inside the grid. Aligning the two means the padding
decision and the interpolator agree about where the grid is. Both edges move
up by half a spacing relative to today, on isotropic grids included.

`grid_bounds` is retained for the box semantics that `DescribeGeometry` and
diagnostics want, but after this inventory no correctness path calls it.

#### 2.6.2 `IsInGrid` — 8 call sites

| site | context |
|---|---|
| `src/Grid.cpp:42` | inside `interpolate_density` |
| `src/Metric.cpp:328`, `:414`, `:520`, `:635`, `:851`, `:947` | per-atom and per-shell sampling prechecks |
| `src/DensityCalculator.cpp:821` | precheck before the paired observed/calculated reads |

All eight take the same replacement, a single helper so the in-grid predicate
is written once:

```cpp
/// True when (x, y, z) lies within the node span on all three axes, i.e. the
/// domain over which interpolate_density returns interpolated data.
bool grid_contains(const GridParams& gp, double x, double y, double z);
```

`grid_contains` is defined as **steps 2 and 3** of §3.2 taken together — the
non-finite rejection and the fractional-index range test, in that order — so a
precheck can never disagree with the interpolation that follows it. Step 2 is
part of the predicate, not a preamble to it: a NaN coordinate is *not*
contained, and §3.2 explains why the two steps cannot be collapsed into one
comparison chain.

The domain narrows: `OEScalarGrid::IsInGrid` is bounding-box based
(`oesystem/api/oesystem/grid.h:129-133`), so it admitted an outer shell half a
spacing deep on each face. `grid_contains` excludes that shell. This is a
deliberate correction — the old domain claimed data where the grid has none —
and §4.2 measures its effect rather than assuming it is nil.

**What the shell contained is a measurement, and an earlier draft of this
paragraph got it wrong.** That draft said OpenEye "extrapolated rather than
interpolated" there. It does not. `OELinearInterpolate`
(`oesystem/grid_util.h:195-213`) returns `outside_grid_val` whenever any axis
has `ixf < 0` or `(unsigned)ixf + 1 >= dim`, and measurement on a 4³ isotropic
grid confirms it: at fractional index -0.25 and at +3.25 the call returns the
supplied default, not an extrapolated value. So the shell has never yielded
density.

That distinction decides which sites the narrowing actually moves, and the
answer is not "all of them":

- **`src/Grid.cpp:42`, feeding `OEFloatGridLinearInterpolate`.** No change.
  A shell point returns `default_value` today and returns `default_value`
  under `grid_contains`; only the layer that decides so differs.
- **`src/DensityCalculator.cpp:821`, gating the k-scale accumulation.** No
  numerical change. The gated work is
  `sum_obs_calc += obs_val * calc_val; sum_calc2 += calc_val * calc_val;`
  where both values come from `OEFloatGridLinearInterpolate(..., 0.0f)` — so a
  shell atom contributes `0 × 0` to both sums today, and dropping it leaves
  both sums identical.
- **The six `src/Metric.cpp` prechecks.** Real change. `:328` decides whether
  an atom is scored at all: today a shell atom proceeds to
  `get_atom_grid_points`, which walks grid *indices* and never interpolates, so
  it receives a genuine RSCC; under `grid_contains` it becomes NaN. The
  per-shell prechecks at `:414`, `:520`, `:635`, `:851` and `:947` have the
  same shape.

§4.2 carries this split rather than a blanket claim, and the shell-occupancy
probe measures the `Metric.cpp` sites specifically.

#### 2.6.3 `operator[]` — 17 access lines

`OESkewGrid` has no subscript operator. Values are reached through
`GetValues()`, which returns `const float*` on a const grid and `float*` on a
mutable one; the flat index is the §2.2 linearization.

| site | access |
|---|---|
| `src/Grid.cpp:27`, `:35` | `grid_to_vector`, `vector_to_grid` — bulk copy, §3.5 |
| `src/GridOps.cpp:29` | `scale_map` read-modify-write — **two subscripts on one line** |
| `src/GridOps.cpp:50`, `:51`, `:69` | `combine_maps` — `lhs` read, `rhs` read, `result` write |
| `src/GridOps.cpp:88`, `:89` | `diff_to_calc` — `:88` reads **both** `obs_grid` and `diff_grid`, `:89` writes `result` |
| `src/GridOps.cpp:220` | padded-grid write, §5.3 |
| `src/Metric.cpp:157`, `:168` | statistics helpers |
| `src/Metric.cpp:350`, `:351`, `:436`, `:437` | RSCC / RSR paired value reads |
| `src/DensityCalculator.cpp:268` | calculated-map write |
| `src/DensityCalculator.cpp:835` | k-scale multiply in place |

The count is 17 *lines* carrying 19 subscript *expressions*: `:29` and `:88`
each subscript twice on one line. Line counting is what matters for the
migration — each line becomes one or more indexed reads against pointers
hoisted for every grid the line touches. `combine_maps` needs three hoisted
pointers (`lhs`, `rhs`, `result`) and `diff_to_calc` three
(`obs_grid`, `diff_grid`, `result`); an earlier draft listed only the writes
for both functions and would have left the input reads on the vanished
operator.

Each becomes a hoisted pointer plus an indexed read or write — `const float*
v = grid.GetValues();` once outside the loop, then `v[el]`. Hoisting is
required rather than stylistic: calling `GetValues()` inside a loop body
re-enters the OpenEye shared library on every element.

Writes must go through the non-const overload on a grid that already has its
geometry set, because `GetValues()` returns a pointer into storage sized by
`SetDim`; writing before the dims are set is out-of-bounds. §5.3's padded-grid
recipe orders the calls accordingly.

#### 2.6.4 Why the C++ tests need an inventory too

`oegrid/skewgrid.h:38` declares

```cpp
OESkewGrid(const OEScalarGrid &g);
```

with no `explicit`, and `:44` declares `operator=(const OEScalarGrid&)`
alongside it. That converting constructor is the reason the compiler is only a
partial net:

- **Caught.** A `const OEScalarGrid&` return type, an `OEScalarGrid*`
  parameter or member, and any site naming `OEScalarGrid` where the new
  signature names `OESkewGrid` by pointer — no implicit conversion applies
  through a pointer, so these fail to build.
- **Not caught.** An `OEScalarGrid` local passed by value or by
  `const&` to a function that now takes `const OESkewGrid&`. The converting
  constructor fires silently, a temporary skew grid is materialised per call,
  and the test keeps compiling and passing while exercising a conversion path
  the production code never takes.

The second class is where a test can go green without testing what it names.
`tests/cpp/fixtures.h` is the concentration point — 12 `OEScalarGrid` lines in
the shared fixture header, so a single unconverted helper there feeds
temporaries into every test that uses it.

**Lines, not occurrences.** `git grep -c` counts matching *lines*; a line
naming the token twice counts once. The distinction is small here and it is
still worth stating, because the same conflation was a blocking finding
against §2.7's `swig/maptitude.i` figure one round earlier and it recurred
here. The measurements, both at `HEAD`:

- `git grep -c OEScalarGrid -- 'tests/cpp/*'`, summed across files — **154
  matching lines**.
- `git grep -o OEScalarGrid -- 'tests/cpp/*' | wc -l` — **155 occurrences**.

They differ by exactly one line, `tests/cpp/fixtures.h:92`:

```cpp
static inline std::pair<OESystem::OEScalarGrid, OESystem::OEScalarGrid>
```

which is why `fixtures.h` is 12 lines but 13 occurrences. Every other file's
two counts agree — the totals differ by exactly one and `fixtures.h` supplies
that one, so no other file can. The table below and the per-task assignment
built on it are **line** counts, sized against `git grep -c`. Exit criterion
13 counts nothing: it is a `git grep -n` filtered against a marker comment,
for the reason given below. A line count sizes the work; it cannot audit it.

The C++ test surface at `HEAD`, by `git grep -c OEScalarGrid -- 'tests/cpp/*'`
— 154 matching lines across 11 files:

| file | matching lines |
|---|---|
| `tests/cpp/generate_pins.cpp` | 26 |
| `tests/cpp/test_grid_ops.cpp` | 23 |
| `tests/cpp/test_metric_characterization.cpp` | 22 |
| `tests/cpp/test_metric_analytic.cpp` | 21 |
| `tests/cpp/test_grid_ops_characterization.cpp` | 16 |
| `tests/cpp/test_input_validation.cpp` | 16 |
| `tests/cpp/fixtures.h` | 12 |
| `tests/cpp/test_density_calculator_characterization.cpp` | 10 |
| `tests/cpp/test_fixtures.cpp` | 5 |
| `tests/cpp/test_grid_io.cpp` | 2 |
| `tests/cpp/grid_summary.h` | 1 |

**The enforcement is a grep, not a build — but the conversion is not deferred
to the grep.** Every one of the 154 lines is assigned by file to Task 3 or
Task 4, the same task that switches the sources those files test. Nothing is
left as residue for a later sweep, because a control that still reaches the
carrier through the implicit conversion is not a control, and Tasks 3, 4 and 6
are all called green on the strength of these files:

| task | files | matching lines |
|---|---|---|
| 3 | `tests/cpp/fixtures.h`, `tests/cpp/test_fixtures.cpp`, `tests/cpp/grid_summary.h`, `tests/cpp/test_grid_ops.cpp`, `tests/cpp/test_grid_ops_characterization.cpp`, `tests/cpp/test_grid_io.cpp`, and the three `wrap_and_pad_grid` lines of `tests/cpp/test_input_validation.cpp` (`:850`, `:867`, `:870`) | 62 |
| 4 | `tests/cpp/generate_pins.cpp`, `tests/cpp/test_metric_characterization.cpp`, `tests/cpp/test_metric_analytic.cpp`, `tests/cpp/test_density_calculator_characterization.cpp`, and the other 13 lines of `tests/cpp/test_input_validation.cpp` (`:536-777`, the metric validation tests) | 92 |

Two placements in that table are load-bearing rather than clerical.
`tests/cpp/fixtures.h` is Task 3's *first* edit, not one of its last: it is the
shared fixture header every other file in both rows reaches the carrier
through, so converting it first turns most of the remaining sites into
compiler errors instead of silent conversions. And
`tests/cpp/generate_pins.cpp` is in Task 4 rather than Task 7 for the sharper
reason — Task 7 *runs* that generator to regenerate the pins (§4.6). A
generator still on `OEScalarGrid` would mint the new pins through the very
conversion this section exists to remove, and the pins would then encode it.

**Task 7's role is an audit, not a migration.** It asserts that every
`OEScalarGrid` line still standing in `tests/cpp` is one a task kept on
purpose and said why.

**The allowlist lives on the line, not in a side file.** A deliberate use
carries the marker comment `// OE-SCALARGRID-OK: <reason>` on the same line
as the token, and "registering" an entry means writing that comment in the
same commit as the line. The audit is then one command, and it must print
nothing:

```bash
git grep -n OEScalarGrid -- 'tests/cpp/*' | /usr/bin/grep -v 'OE-SCALARGRID-OK'
```

A committed side file keyed on file and line is the obvious alternative and
is worse here. Tasks 1 through 4 would register entries and Task 7 would
check them, with Tasks 5 and 6 in between, so any unrelated edit above a
registered line would silently invalidate the record — and a stale entry
fails closed on a legitimate line while a genuinely unallowed line can take
the number the legitimate one vacated. The marker travels with the line it
describes, so there is no interval for it to go stale in, and the reason
sits where a reader of the test finds it.

**The audit command is `-n`, not `-c`, and the difference is the whole
control.** `-c` reports one count per file. It cannot say *which* lines
survived, so there is nothing for the marker filter to run against — and it
passes unchanged when an unmarked line replaces a marked one in the same
file, which is exactly the mistake this sweep exists to catch. `-c` is used
in this section only as the measurement that produced the 154, above; it is
never the audit.

**Half the audit is mechanical and half is review, and the difference is
worth stating.** The command above proves that every survivor carries a
marker. It cannot judge whether the reason is a good one, and nothing in it
bounds how many survivors there are. So Task 7 also lists the marked lines
with their reasons in its report, and review checks them against this
section.

Markers exist because some `OEScalarGrid` uses are legitimate and must
survive — each one constructs the old carrier *on purpose*, as the reference
the new one is checked against. Two are expected, and both are named by the
section that specifies the test:

| site | why it survives |
|---|---|
| §3.4's equivalence guard, in `tests/cpp/test_grid_ops.cpp` | its retained isotropic form "constructs an isotropic `OEScalarGrid`, builds the `OESkewGrid` from it" (§3.4), which is what lets the comparison outlive the OpenEye path. Task 2 writes the guard against the live OpenEye call; **Task 3** reduces it to the retained form — the switch it lands is what removes that call — and writes the marker |
| §5.3's padded-grid reproduction test (Task 3) | builds an `OEScalarGrid(minmax, sp)` as the reference the `OESkewGrid` recipe must reproduce |

§4.2's isotropic invariance control is **not** on this list, and an earlier
draft of the table wrongly put it there. §4.2 specifies no `OEScalarGrid`
construction: its control loads `tests/data/test_map.ccp4` through the reader
— which yields an `OESkewGrid` after the switch — and compares metrics
against pins recorded before it. "`test_map.ccp4` is identical under both
carriers" is an Appendix measurement taken during design, not a test the
phase writes. If Task 4's probe turns out to need the old carrier after all,
it marks the line under the same rule as any other addition.

The two are expected, not exhaustive: any further deliberate `OEScalarGrid`
construction is permitted on the same terms, and the terms are the marker,
reason included, written by the task that writes the line — whether that line
is newly written or one of the 154 kept on purpose.

An unmarked hit is a defect in whichever task left it, and the tree names
that task without anyone having to remember which: for a survivor of the 154,
it is the task the per-task table above gives that file to, Task 3 or Task 4;
for a line not in that inventory, `git log -S` on the line's text identifies
the commit that introduced it. Either way it goes back there and is not fixed
in Task 7. Four tasks write C++ test *source* under `tests/cpp` and so can
leave one — Task 1 (§4.4's rejection suite, in
`tests/cpp/test_input_validation.cpp`), Task 2 (the §3.4 guard, in
`tests/cpp/test_grid_ops.cpp`), Task 3 and Task 4. Task 5 writes no
`tests/cpp` source: its surface is the SWIG interface and the Python-side
files §2.7 inventories, plus the `README.md` twin of the
`python/maptitude/__init__.py` docstring — a twelfth file the `*.py` grep
does not reach. §5.1's Task 5 row is the authoritative list; what this
paragraph needs is only that none of it sits under `tests/cpp`. Task 6's
`gemmi` control is a Python test (§4.5). Task 7 does rewrite one file here —
`tests/cpp/pin_values.h`, in the regeneration step — but its content is
generated numeric pin data; it matches the sweep's pattern zero times at
`HEAD` and is not among the 11 files inventoried above. None of that is
load-bearing: the routing rule holds whether or not the expectation does.
Exit criterion 13 carries the grep.

### 2.7 SWIG and the Python surface

`swig/maptitude.i` needs skew analogues of four pieces of P1 Task 14
machinery:

- the **forward declaration**. `:147-151` declares
  `namespace OESystem { class OEScalarGrid; ... }`; the typemaps below will
  not resolve the type without the corresponding `class OESkewGrid;` entry.
  This is easy to miss because it sits ~140 lines above everything else in
  this list.
- `DEFINE_OE_TYPE_CHECKER(oeskewgrid, "openeye.oegrid", "OESkewGrid")`
- `OE_CROSS_RUNTIME_REF_TYPEMAPS` and
  `OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS` for `OESystem::OESkewGrid`
  (currently instantiated for `OEScalarGrid` at `:526-534`)
- an `%typemap(out) OESystem::OESkewGrid*` calling a new
  `_maptitude_wrap_as_oe_skew_grid`

The return-type helper is the highest-risk single function in the phase, so
its structure is specified rather than summarized. `_maptitude_wrap_as_oe_skew_grid`
keeps every layer of the existing `_maptitude_wrap_as_oe_grid`
(`swig/maptitude.i:292-386`), in this order:

1. `NULL` grid returns `Py_RETURN_NONE`.
2. Import `openeye.oegrid`, fetch the `OESkewGrid` class, call it with no
   arguments to get a default-constructed Python-side grid. Every failure path
   `delete grid` before returning.
3. Extract `this` and reinterpret it as `OESystem::OESkewGrid*`; a `NULL`
   pointer raises `RuntimeError`.
4. **Copy-assign inside `try`/`catch`**: `*dest = *grid;`, catching
   `std::bad_alloc` (return `PyErr_NoMemory()`) and `std::exception` (raise
   `RuntimeError` with `what()`). The out typemap is emitted outside SWIG's
   generated try/catch, so an escaping exception aborts the interpreter.
5. **Post-copy validation, itself inside `try`/`catch`.** `operator=` routes
   through geometry setters that report failure by returning `false`, and
   `operator=` ignores that return, leaving the destination silently at its
   default 1×1×1. The check must therefore compare *skew* geometry:
   `same_grid_geometry` (§2.1) plus equal `HasUnitCell()` and, when present,
   equal cell parameters; equal `HasSpaceGroup()` and `GetSpaceGroup()`; and
   equal `GetSize()`. It must **not** use `OEGridSameGeometry`, which the
   current helper calls at `:368` — on a skew grid that comparison is dims,
   mids and scalar `GetSpacing()`, which cannot see per-axis geometry or the
   cell, so it would pass on exactly the corruption it is there to catch.

   **The catch is not optional, and this is the trap.** Today's validation
   block sits *outside* the step-4 try/catch (`swig/maptitude.i:361-380`),
   which is safe only because `OEGridSameGeometry` does not throw.
   `same_grid_geometry` does: §2.1 routes both operands through
   `get_grid_params`, whose check 1 rejects any axis with fewer than two
   nodes. A silently failed `operator=` leaves the destination
   default-constructed — measured, that is 1×1×1 with `HasUnitCell() == false`
   — so `same_grid_geometry` would throw `GridError` in **precisely** the
   failure case the check exists to detect, from outside any handler, at the
   CPython boundary, aborting the interpreter instead of raising. §2.2's
   rejection contract already noted that the SWIG helper legitimately holds a
   default 1×1×1 grid; this is the consequence of that note.

   Step 5 therefore runs inside its own `try`, and a caught `std::exception`
   is treated as **a positive detection of copy failure**, not as an error to
   propagate: clean up (`Py_DECREF` both references, `delete grid`) and raise
   `RuntimeError` carrying the same diagnostic the `false` branch builds, with
   `what()` appended so a genuinely malformed *source* grid is
   distinguishable from a failed copy. Both exits are the same
   `PyErr_SetString(PyExc_RuntimeError, …)` shape the current helper uses, so
   the Python-visible contract is unchanged from P1 Task 14: a corrupt copy
   raises, never returns a plausible-looking wrong grid, and never aborts.
6. `delete grid` — we own it — and return the Python object, which has owned
   `dest` throughout.

**Copy-assign into a default-constructed Python-side grid; never swap the
`this` pointer.** The two objects come from different allocators, and
pointer-swapping is the cross-allocator double free P1 fixed.

The pattern transfers. Measured: `openeye.oegrid.OESkewGrid()` is
default-constructible (1×1×1, no cell, no space group), and the copy path is a
deep copy carrying dims, unit cell, space group, title, midpoints, and all
values, with the copy independent of the source. `OESkewGrid` declares
`operator=(const OESkewGrid&)`, so the assignment resize that `OEScalarGrid`'s
helper relies on is available.

#### The Python break is not one method

An earlier draft said "one visible Python break: `OESkewGrid` is not
subscriptable." That is the recurring defect again, and the measurement is
much wider. `set(dir(OEScalarGrid)) - set(dir(OESkewGrid))` in the project
`.venv` on OpenEye 2026.1.0:

| class | missing from `OESkewGrid` |
|---|---|
| value access | `__getitem__`, `__setitem__`, `__iter__`, `GetValue`, `SetValue`, `SetAll`, `CheckValues` |
| containment | `IsInGrid` |
| index/coordinate maps | `GridIdxToElement`, `GridIdxToSpatialCoord`, `SpatialCoordToElement`, `SpatialCoordToGridIdx`, `GetXIdx`, `GetXInc`, `GetX`/`GetY`/`GetZ` |
| box geometry | the `GetXMin`/`GetXMax` family, `SetXDim`, `SetXMid`, `IsXMidSet` |
| construction | the extents-box constructor `OEScalarGrid(OEDoubleArray, spacing)` |

`GetSpacing()`, `GetXMid()`, `GetSize()` and the `GetXDim()` family survive, so
the geometry assertions in the existing tests still compile.

**The C++ substitution does not transfer to Python.** In C++, `GetValues()`
returns `float*` and writes go straight through it. From Python it returns a
**`list` copy**: measured, assigning into the returned list leaves the grid
unchanged. So `grid[i] = v` has no Python one-liner replacement —
`grid.GetValues()[i] = v` compiles, runs, and silently does nothing, which is
worse than the break it replaces.

The measured Python migration, every call returning `True`:

```python
# construct — the §5.3 recipe, in Python
g = oegrid.OESkewGrid()
assert g.SetDim(nx, ny, nz)
assert g.SetUnitCell(nx * sx, ny * sy, nz * sz, 90.0, 90.0, 90.0, nx, ny, nz)
assert g.SetMid(mx, my, mz)

# write — bulk only, never element-wise
arr = oechem.OEFloatArray(g.GetSize())
for i in range(g.GetSize()):
    arr[i] = value
assert g.SetValues(arr, g.GetSize())        # SetValues(OEFloatArray, int) -> bool

# read — a list copy; fine to read, useless to write
values = g.GetValues()
```

An `OESkewGrid(const OEScalarGrid&)` conversion also exists and is the shorter
path for tests that only need a fixture: build the scalar grid the old way,
then wrap it. Task 5 chooses per test; the conversion is preferred where the
test is about maptitude's behaviour rather than about skew construction.

#### The Python break, inventoried by grid flow

Three earlier drafts got this inventory wrong, in three different ways, and
every error is worth naming because each one determines how the fourth is
built. The first named only subscripting. The second enumerated missing
*methods* across `tests/python` — it claimed 19 sites while its own table
listed 22, and its grep scope missed `benchmarks/` entirely. The third fixed
the frame and the scope but built its grep from an incomplete method list: it
omitted the midpoint setters its own table three paragraphs above lists as
missing, omitted `GetSpacing()` because that method *survives*, and could not
see subscripting at all, because `grid[i]` is not a method name a grep for
`.Method(` can match.

Enumerating missing methods is the wrong frame. The typemap change breaks
every site that passes an `OEScalarGrid` **into** maptitude even when it calls
no vanished method at all: `tests/python/test_wrapper_hygiene.py` alone has 24
such calls. So the inventory is built by **grid-valued flow**, in three
classes:

1. **Grids constructed in Python and passed into maptitude.** Construction
   must move to the recipe above, or to the `OESkewGrid(const OEScalarGrid&)`
   conversion. `oegrid.OEScalarGrid(minmax, sp)` has no skew analogue at all.
2. **Grids returned from maptitude and read in Python.** `GetValue(i)` and
   `grid[i]` become `GetValues()`; `IsInGrid` becomes the narrowed domain of
   §2.6.2, so those assertions are re-derived rather than re-spelled.
3. **Grids that live and die inside Python without crossing the boundary.**
   These need no change — but they must be *shown* not to cross, not assumed
   not to, which is what caught `benchmarks/helpers.py`.

**A surviving method can still be a break.** `GetSpacing()` exists on
`OESkewGrid` and returns a misleading scalar (§2.1) — exit criterion 7 greps
it out of C++ for exactly that reason, and the same rule has to apply to
Python. Five lines read it: `benchmarks/helpers.py:93,190`,
`tests/python/test_validation.py:147`, `benchmarks/bench_scoring.py:60`, and
`tests/python/test_grid_wrapper.py:51`. Two of the five already run against
anisotropic data; the paragraph on `benchmarks/helpers.py` below says which
two, and why the other three are no less obliged to move. Restricting the
inventory to *vanished* methods would have missed all five, and with them
`benchmarks/bench_scoring.py`, whose sole line in the table is that
`GetSpacing()` call.

The surface at `HEAD`, by

```
git grep -n "oegrid.OEScalarGrid(\|\.SetValue(\|\.GetValue(\|\.IsInGrid(\|\.ElementToSpatialCoord(\|\.GetSize()\|GetXMin()\|GetYMin()\|GetZMin()\|\.SetXMid(\|\.SetYMid(\|\.SetZMid(\|\.GetSpacing()\|OEFloatGridLinearInterpolate" -- '*.py'
```

is **88 lines across 11 files**. No exclusion is applied and none is needed:
the checked-in SWIG proxy `python/maptitude/maptitude.py` matches this
pattern zero times, so the command above reproduces the table verbatim.

| file | lines | note |
|---|---|---|
| `tests/python/test_grid_wrapper.py` | 21 | class 1 and 2 |
| `tests/python/test_validation.py` | 17 | class 1 and 2; includes 9 min-family calls at `:163-165,189-191,216-218` |
| `benchmarks/helpers.py` | 16 | class 1 — **the canonical loader**, see below |
| `tests/python/test_mask_typemap.py` | 11 | class 1 |
| `tests/python/test_wrapper_hygiene.py` | 10 | class 1 and 2 |
| `tests/data/make_test_map.py` | 4 | class 3 — writes an asset, never scores |
| `tests/python/test_maptitude.py` | 4 | class 1 |
| `tests/python/test_exceptions.py` | 2 | class 1 |
| `benchmarks/bench_fc_density.py` | 1 | class 2 |
| `benchmarks/bench_scoring.py` | 1 | class 2 — `GetSpacing()` at `:60` |
| `python/maptitude/__init__.py` | 1 | **not test code** — see below |

**Two further lines are invisible to any method-name grep** and must be swept
separately: `tests/python/test_maptitude.py:198-199`, `obs_grid[i] = val` and
`calc_grid[i] = val`. Subscript assignment is the break §2.7's first draft
named, and it has no `.Method(` form. The sweep is a scan for integer
subscripting and for iteration over a grid across the in-scope Python files;
at `HEAD` it returns exactly these two lines and no iteration site. So
`tests/python/test_maptitude.py` is 6 lines and the phase total is
**90 lines across 11 files**.

Three of those rows are the reason the frame had to change.

**`benchmarks/helpers.py` is shipped test infrastructure, not a benchmark.**
`load_ccp4_grid` and `load_mrc_grid` are the single canonical map readers, and
`tests/python/test_validation.py` imports them through the `conftest.py`
`sys.path` wiring rather than duplicating header parsing. They build
`oegrid.OEScalarGrid()` at `:88` and `:170`, and `wrap_and_pad` builds
`OEScalarGrid(minmax, sp)` at `:235` and fills it with
`OEFloatGridLinearInterpolate` at `:242`. Every Tier 3 assertion in the Python
suite flows through this file, so it converts with the tests, not after them.

Two of its call classes, five lines between them, are the hardest part of the
whole Python migration, and neither class is a missing method. `:94-96` set
the three midpoints individually —
`SetXMid`/`SetYMid`/`SetZMid` are gone, so the MRC `ORIGIN` fix in
`load_mrc_grid` has to move onto `SetMid(mx, my, mz)`. `:93` and `:190` read
`sp = grid.GetSpacing()`, and the two sit in different functions rather than
in one shared loader idiom: `:93` is inside `load_mrc_grid` and feeds exactly
the midpoint arithmetic at `:94-96`, while `:190` is inside `wrap_and_pad`
(`:178`), which is handed a grid rather than loading one and threads that one
scalar through the padding decision, the padded extents at `:235` and the
interpolation at `:242`. `load_ccp4_grid` (`:148-175`) reads no spacing at
all. Both call sites have to derive three spacings the way §2.2 does.

`wrap_and_pad` is the one that meets anisotropic data today. Every caller
hands it a grid from `load_ccp4_grid` — `benchmarks/bench_scoring.py:156`,
`benchmarks/bench_fc_density.py:44`, `benchmarks/bench_accuracy.py:44`, and,
through the duplicate `_wrap_and_pad_grid`,
`tests/python/test_validation.py:481`. Three of those four iterate the same
three `tests/assets/mapq` assets and the fourth
(`benchmarks/bench_scoring.py:155`) passes `340d` alone, so between them the
callers cover all three — and all three are anisotropic by their own headers
(`1d26` 0.902083/0.902083/1.021667, `3q9g` 0.912972/0.912972/0.923550, `340d`
0.719667/0.719667/0.697778; the isotropic `tests/data/test_map.ccp4` never
reaches `wrap_and_pad`). So
`helpers.py:190` and its duplicate at `tests/python/test_validation.py:147`
are the two of the five `GetSpacing()` lines that already run against an
anisotropic map. The other three do not: `:93` and
`benchmarks/bench_scoring.py:60` — the latter inside the `else:` EM branch —
are on the EM path, whose sole asset `390_emd_30342_A_z4.mrc` is isotropic to
the bit (all three header-derived spacings are `0x3f8e76c9` in `float`), and
`tests/python/test_grid_wrapper.py:51` compares two synthetic grids built by
`_make_grid()`. Isotropic today is not a reason to leave the other three: the
scalar becomes wrong the moment a caller supplies an anisotropic map, and
after the switch it is silently wrong rather than absent.

**`python/maptitude/__init__.py:15-16` is the package's own usage docstring**
— `oegrid.OEScalarGrid()` followed by `OEReadGrid`. After the switch that
example does not work. It becomes `oegrid.OESkewGrid()`, which is also the
better story: `OEReadGrid` into a skew grid is the read path this whole phase
exists to enable. `README.md` carries one further occurrence of the same
example. The four `OEScalarGrid` mentions in
`python/maptitude/maptitude.py` are generated docstrings and regenerate from
`swig/maptitude.i`; they are not edited directly.

Line numbers here are a `HEAD` snapshot. Task 5 regenerates the grep as its
first step and works from that, per §2.6's second boundary.

The CHANGELOG records the whole surface, not just subscripting: any downstream
Python code that constructs a grid for maptitude, or reads one element-wise
from a maptitude return, has to move — and so does any code that reads
`GetSpacing()` off a grid it will hand to maptitude. That last class is the
one worth spelling out for downstream readers, because it is the only one
that does not announce itself: the method still exists, the call still
returns a float, and on an anisotropic map the float is wrong.

**The `OEScalarGrid` SWIG machinery is removed, not retained.** Its 42
occurrences on 40 lines in `swig/maptitude.i` are the forward declaration (`:148`), the
type checker (`:284`), the return-type helper (`:291-339`), the typemap
instantiations (`:526-530`), roughly 25 function signatures (`:774-886`), and
four docstring mentions. Once no signature names `OEScalarGrid`, the checker
and typemaps are dead code and go with them.

Maptitude therefore does **not** accept an `OEScalarGrid` from Python as a
convenience conversion. That would be a second code path — which the
compatibility budget rules out — and worse, it would silently supply a grid
with no unit cell and no space group. Callers convert explicitly with
`oegrid.OESkewGrid(scalar_grid)` and set the cell themselves, so the loss is
visible at the call site.

`GetUnitCell` uses `float&` out-parameters and is uncallable from Python.
Maptitude exposes a value-returning accessor instead:

```cpp
/// Unit cell of a skew grid: a, b, c in Angstroms, alpha, beta, gamma in degrees.
struct UnitCellParams { double a, b, c, alpha, beta, gamma; };
UnitCellParams get_unit_cell(const OESystem::OESkewGrid& grid);
```

Grids carrying no cell (`HasUnitCell()` false) raise the typed exception P1
established rather than returning zeros.

---

## 3. Interpolation ownership

### 3.1 Why maptitude must own it

Every OpenEye interpolation entry point takes `OEFixedFloatGrid` or
`OEScalarGrid`. None takes `OESkewGrid`. Routing through `AsRegularGrid()`
would reintroduce the defect (§2.1). So the carrier switch requires maptitude
to implement trilinear interpolation.

The surface is small. Interpolation funnels through four chokepoints:

| site | current call |
|---|---|
| `src/Grid.cpp:49` | `OEFloatGridLinearInterpolate` inside `interpolate_density` |
| `src/DensityCalculator.cpp:822` | direct, observed density |
| `src/DensityCalculator.cpp:824` | direct, calculated density |
| `src/GridOps.cpp:220` | direct, resampling into the padded grid |

All four collapse onto one implementation. The three direct calls become calls
to `interpolate_density`.

### 3.2 The implementation

```
1. fx, fy, fz  <- grid_fractional_index(gp, x, y, z)          (§2.5)
2. if any f_i is not finite: return default_value
3. if any f_i < 0 or f_i > n_i - 1: return default_value
4. i0_i = clamp(floor(f_i), 0, n_i - 2); t_i = f_i - i0_i   (clamped i0, so
   a point on the far face gives t_i = 1.0 rather than indexing past the end)
5. fetch the 8 corner values from GetValues() using
   el = iz*n_x*n_y + iy*n_x + ix                              (§2.2)
6. trilinear blend in t_x, t_y, t_z
```

`GetValues()` returns `const float*` in C++, so the fetch is a direct indexed
read with no per-call allocation.

**Step 2 is not redundant with step 3.** NaN compares false against both `< 0`
and `> n_i - 1`, so a NaN coordinate passes step 3 unchallenged and reaches
`floor`, whose result is unspecified, and then an out-of-range index. The
`IsInGrid` this replaces returns false for NaN
(`oesystem/api/oesystem/grid.h:129-133`), so omitting step 2 would be a
silent regression from the current behaviour into undefined behaviour. NaN
reaches here for real: `interpolate_density_periodic` computes `std::fmod`
against caller-supplied cell edges, and `x - gp.x_origin` is NaN whenever a
caller passes an infinite coordinate. The test is written positively —
`std::isfinite(fx) && std::isfinite(fy) && std::isfinite(fz)` — rather than as
a negated comparison chain, because that is what the P1 validation idiom uses
and it cannot be defeated by NaN's comparison semantics.

Steps 2 and 3 together are `grid_contains` (§2.6.2); `interpolate_density`
calls it rather than restating the predicate, so the eight prechecks and the
interpolator cannot drift apart.

The bounds test replaces `OEScalarGrid::IsInGrid`, which
`interpolate_density` currently calls at `src/Grid.cpp:42` and which does not
exist on `OESkewGrid`. The closed-interval convention is stated once here: a
point exactly on the far face (`f_i == n_i - 1`) is inside, and clamping `i0`
to `n_i - 2` makes the blend well defined there — `t_i` reaches exactly 1.0,
so that axis contributes only its far node and the blend degenerates to an
interpolation over the remaining axes.

**What the blend returns on the far face depends on the other two axes, and
saying "the node value" is wrong for most of the face.** With all three axes
pinned at `n_i - 1` the result is the far-corner node. With one axis pinned
and two fractional it is a bilinear interpolation across the far face; with
two pinned and one fractional, a linear interpolation along the far edge. The
general statement is: the result is the clamped trilinear blend of the
boundary cell, which is exactly what steps 4–6 compute with no special case.
An earlier draft wrote "far-node value" for the whole region — the recurring
defect, quantifying over face and edge samples while describing only the
corner. §3.4 and §4.2 use the corrected wording, and the Task 2 boundary
suite tests the three subcases separately.

**The closed interval is a deliberate departure from OpenEye, and it is the
one place where the new interpolator returns a different number from the code
it replaces.** `OELinearInterpolate` (`oesystem/grid_util.h:207-211`) returns
`outside_grid_val` whenever `(unsigned)ixf + 1 >= xdim`, which on the exact far
face — where `ixf == xdim - 1` — is true. Measured on a 4³ isotropic grid
holding values `0..63` with `default = -99`: sampling along x at `f = 2.999999`
returns 2.9999990, and at `f = 3.0` exactly returns **-99.0**.

The departure is intentional. `f_i == n_i - 1` is a node; the grid holds a
measured value there. Returning the caller's `default_value` at a real data
point is the defect, not the contract, and it is the same class of error as
the min-family convention §2.6.1 unwinds — an inherited edge convention that
no call site wanted. Consequences: §3.4 scopes the equivalence guard around
it, and the CHANGELOG records it. **This one does move metrics.**
`interpolate_density` is reached from `src/Metric.cpp:781,861,879,955` and
`src/DensityCalculator.cpp:683`, so §4.2 lists it under *expected to move* and
gives it a dedicated "far face" bucket in the shell-occupancy probe; §1.1
lists it among the four corrections that move a score, not among the two that
move only pins. An earlier draft of this paragraph said the opposite — the
text belonged to §3.3's periodic path, which genuinely is unreachable from
both files, and was pasted here by mistake.

Required boundary cases for the Task 2 test suite, each asserted explicitly:
NaN and both infinities on each axis; `f_i` exactly `0` and exactly
`n_i - 1`; one ULP outside each; and a point in the outer half-spacing shell
that the old `IsInGrid` admitted and `grid_contains` rejects.

### 3.3 The periodic variant

`interpolate_density_periodic` wraps in Cartesian space before delegating.
Its wrap origin changes, and this is a behaviour change, not a refactor.

The current code wraps about `grid.GetXMin()` (`src/Grid.cpp:77-79`) — the
bounding-box edge — while `get_atom_grid_points` treats
`ElementToSpatialCoord(0)` as the origin and says so in a comment at
`src/Grid.cpp:116-118`. The two disagree by half a spacing today. Since
`OESkewGrid` has no `GetXMin`, the choice is forced, and the node origin is
the correct one: it makes the two paths consistent and it is the position the
file actually specifies.

Consequence: periodic interpolation results shift by half a spacing near the
wrap boundary. Nine call sites in `tests/cpp/test_grid_ops.cpp` exercise this
path and are expected to move. No metric moves with them: §4.2 lists this
shift under what is *unchanged* and carries the grep that proves it —
`interpolate_density_periodic` appears nowhere in `src/Metric.cpp` or
`src/DensityCalculator.cpp`. §1.1 therefore lists it among the two
corrections that move a pin without moving a metric. The change is recorded in
the CHANGELOG.

### 3.4 The equivalence guard

The new implementation must agree with `OEFloatGridLinearInterpolate` to float
epsilon on isotropic grids **over the domain where OpenEye interpolates**, and
must differ from it in exactly one measured place. Both halves are asserted.
This test is written and passing **before** the carrier switch lands, while
both code paths still exist — that ordering is the whole reason interpolation
is Task 2 rather than a step inside the switch.

The domain split, in fractional-index terms on each axis, is measured in §3.2:

| region | OpenEye today | new implementation | guard |
|---|---|---|---|
| any `f_i < 0` | `default_value` | `default_value` | equal |
| `floor(f_i) + 1 < n_i` on all three axes | blended | blended | **equal to float epsilon** |
| `f_i == n_i - 1` on any axis, others inside | `default_value` | clamped boundary-cell blend (§3.2) — far corner, far-face bilinear, or far-edge linear according to how many axes are pinned | **asserted different**, both values named |
| any `f_i > n_i - 1` | `default_value` | `default_value` | equal |
| any `f_i` non-finite | `default_value` (`IsInGrid` rejects) | `default_value` (step 2) | equal |

The equivalence half samples only the second row. Writing it as a blanket
"agrees on isotropic grids" is what an earlier draft did, and it is false: a
sampler that happens to land on the far face fails a test that is supposed to
be proving the implementation correct. The third row gets its own named test
asserting `default_value` from the old path and the computed blend from the
new one, so the difference is pinned rather than tolerated. That test is
**three cases, not one**, because the third row spans three geometries and an
all-corner sample would leave the other two unproven:

- all three axes at `n_i - 1` — expect the far-corner node value exactly;
- one axis at `n_i - 1`, two fractional — expect the bilinear blend of the
  four far-face nodes, computed independently in the test;
- two axes at `n_i - 1`, one fractional — expect the linear blend of the two
  far-edge nodes.

Each asserts `default_value` from `OEFloatGridLinearInterpolate` on the same
coordinates, so the departure is pinned on all three geometries.

Once the switch lands the OpenEye path is gone, so the guard is retained in
its isotropic form only: the test constructs an isotropic `OEScalarGrid`,
builds the `OESkewGrid` from it, and checks maptitude's result on both the
equal region and the far-face divergence — the first against values captured
while the OpenEye path still existed, the second against blends the test
computes for itself.

**Those captured values are a Task 2 deliverable**, and naming the artifact
matters for the same reason naming the reduction's owner does: Task 3
consumes something Task 2 has to have already written, and until now no task
was told to write it. The guard lives in `tests/cpp/test_grid_ops.cpp`,
beside the `interpolate_density` tests already there, and the artifact is a
file-static table in that same translation unit:

```cpp
// Fractional index, then OEFloatGridLinearInterpolate's return at it.
// Captured in Task 2; the guard's reference after Task 3 removes the call.
struct GuardSample { double f[3]; double expected; };
static constexpr GuardSample GUARD_SAMPLES[] = { /* ... */ };
```

Two things about the table are load-bearing. The equivalence half samples a
**fixed, deterministic list** of interior fractional coordinates rather than
a random sweep — a literal cannot be pinned against a coordinate the test
picks at run time. And `expected` is filled from the
`OEFloatGridLinearInterpolate` return at each coordinate, so the column holds
the OpenEye reference rather than maptitude's own output. That is what the
reduction preserves: after Task 3 the guard still compares maptitude against
OpenEye, through a literal instead of a live call. A table filled from
maptitude would only assert that Task 3 did not change Task 2's answer, which
is a weaker property and not the one §3.4 exists for.

Only the equivalence half needs the table. The far-face half's maptitude side
is already "computed independently in the test" above, and its OpenEye side
is `default_value` — a constant, not a measurement — so the reduction drops
the `default_value` assertions and keeps the three computed blends unchanged.

The table does **not** belong in `tests/cpp/pin_values.h`. Task 7 regenerates
that file from the new implementation (§4.6), which would overwrite the
OpenEye reference with maptitude's own output and collapse the guard into
exactly the weaker self-comparison above.

**That reduction is Task 3's**, and naming an owner for it matters because it
is a real edit sitting between the task that writes the guard and the task
that audits the tree. Task 3 is the task whose switch removes the OpenEye arm
the guard compares against: `interpolate_density` is declared at
`include/maptitude/Grid.h:68` and reaches `OEFloatGridLinearInterpolate` at
`src/Grid.cpp:49`, both inside Task 3's `Grid` / `GridOps` surface. Task 3
also writes the surviving `OEScalarGrid` line's `// OE-SCALARGRID-OK` marker
(§2.6.4). The file is one Task 3 already owns: §2.6.4 gives it
`tests/cpp/test_grid_ops.cpp`'s 23 `HEAD` lines, and Task 2's guard lands in
that file before Task 3 converts it — so what Task 3 converts there is those
23 plus whatever Task 2 added, minus whatever stays marked. An earlier draft
left the reduction to "whichever task" performed it, which assigned it to
none of them, and said nothing about where the values it compares against
came from.

### 3.5 Swept up with it

- `Grid.h:43`'s "z-fastest" docstring on `grid_to_vector` is wrong. Corrected
  to x-fastest, with the flat index written out. Three independent
  confirmations: `ElementToGridIdx`, `src/Grid.cpp:150`, and
  `tests/cpp/test_grid_io.cpp:39-59`.
- `grid_to_vector` and `vector_to_grid` move to `GetValues()`, which is a
  contiguous copy rather than a per-element virtual call.
- `vector_to_grid` currently silently truncates when `values.size()` differs
  from `grid.GetSize()` (`src/Grid.cpp:34`). It raises instead.

Performance is expected to improve, because the per-element `operator[]` and
the cross-library interpolation call both go away. **It is measured, not
asserted**: Task 2 records a before/after timing on the `1d26` asset. No
performance claim enters the CHANGELOG without that measurement behind it.

---

## 4. Testing

Five controls, in increasing strength. The weakest confirm the switch did not
break anything; only the strongest can say the new numbers are *right*. §4.6
is not a control — it is the procedure for the pins the controls cannot hold
fixed.

### 4.1 Tier 1 analytic properties (carrier-independent)

The Tier 1 suite asserts properties that hold regardless of carrier: RSCC of a
map against itself is 1, RSR of a map against itself is 0, Q-score bounds,
coverage monotonicity. These must pass unchanged, with no pin regeneration.
A Tier 1 failure means the switch broke the mathematics.

### 4.2 Isotropic invariance (the regression net)

`tests/data/test_map.ccp4` is bit-identical under both carriers — dims
(21,21,21), spacing 0.5, element 0 at (-5,-5,-5), all 9261 values identical,
`IsRegular` true, `HasUnitCell` true, space group 146.

The *carrier* is a no-op on this input. The phase's other corrections are not,
and an earlier draft of this section asserted that every metric computed from
`test_map.ccp4` must be bit-unchanged. That is the repository's recurring
defect — a clause quantifying over more cases than it is true of — so the
claim is split into what is provably unchanged and what is expected to move.

**Unchanged, and asserted as such:**

- Metric algorithms. No formula changes (§1.1).
- The Q-score step resolution (§5.3) takes the minimum of three spacings,
  which on an isotropic grid is the value used today.
- The periodic wrap-origin shift (§3.3) is unreachable from the scoring paths.
  `git grep "interpolate_density_periodic" -- src/Metric.cpp
  src/DensityCalculator.cpp` is empty; the function is called only from
  `src/Grid.cpp`, the SWIG surface, and `tests/cpp/test_grid_ops.cpp`.
- Per-axis spacing derivation. On this asset the derived spacing is **bitwise
  identical** to `GetSpacing()` on all three axes (`0x3f000000`), so every
  expression that previously read the scalar gets the same bits.

**Expected to move, with the reason named:**

- **The in-grid domain narrows at the six `src/Metric.cpp` prechecks**
  (§2.6.2). `grid_contains` excludes the outer half-spacing shell that
  bounding-box `IsInGrid` admitted. An atom in that shell is scored today —
  `get_atom_grid_points` walks grid indices and never interpolates — and
  becomes NaN under the narrowed domain. The narrowing is **not** a value
  change at `src/Grid.cpp:42` or `src/DensityCalculator.cpp:821`, for the
  measured reasons §2.6.2 gives: the shell already returned `default_value`
  from `OEFloatGridLinearInterpolate`, so those two sites compute the same
  numbers either way. An earlier draft claimed the shell had been
  OpenEye-*extrapolated* and that every metric sampling it would move; both
  halves are refuted by measurement.
- **`interpolate_density` returns real data on the closed far face** where it
  returned `default_value` (§3.2, §3.4). Measured: OpenEye returns
  `outside_grid_val` at `f_i == n_i - 1` exactly. Any sampled point landing on
  that plane moves from the caller's default to the clamped boundary-cell
  blend — the far-corner node only when all three axes are pinned, otherwise a
  face or edge interpolation (§3.2). On
  `test_map.ccp4` this is what the shell-occupancy probe must also count —
  it is a measure-zero set in the continuum but not in practice, because atoms
  and shell points land on node planes whenever a fixture is built on the grid
  lattice.
- **`DensityCalculator::Calculate`'s FFT sampling origin moves** by half a
  spacing (`src/DensityCalculator.cpp:675-680`, §2.6.1). Its output map
  therefore changes on isotropic input, and so does anything a fixture builds
  from it. `src/Metric.cpp` does not call `Calculate` — RSCC and RSR require a
  caller-supplied `calc_grid` (`src/Metric.cpp:314,400`) — so this reaches the
  metric pins only through fixtures that construct `calc_grid` that way.
- **`wrap_and_pad_grid`'s padding test moves** by half a spacing at both edges
  (§2.6.1). It is unreachable from `src/Metric.cpp` and
  `src/DensityCalculator.cpp`, so it moves no metric, but it is public API and
  its own pins in `tests/cpp/test_grid_ops.cpp` are affected.

This is still a usable regression net, but it nets a smaller area, so Task 4
must **measure** which side of the line each metric falls on rather than
assume. The instrument is a shell-occupancy probe: for each metric on
`test_map.ccp4`, walk the points it samples and count them into three buckets,
in fractional-index terms per axis:

| bucket | condition | consequence if nonzero |
|---|---|---|
| outer shell | any `f_i < 0` or `f_i > n_i - 1`, and inside the old box | that metric's pin moves — narrowing (§2.6.2) |
| far face | any `f_i == n_i - 1`, all others inside | that metric's pin moves — closed interval (§3.2) |
| interior | everything else | no contribution from either change |

A metric whose first two buckets are both zero converts "expected to move"
into "proven unchanged," and the bit-invariance assertion is kept for it. A
nonzero count in either bucket is recorded with the count and the bucket, and
that metric's pin is regenerated under §4.6 with the shift attributed to the
named cause. Two buckets rather than one because the two changes push in
opposite directions — the narrowing removes points, the closed interval adds
data at points that returned a default — and a single count could not tell a
reviewer which produced a given delta.

Running the probe before the switch lands — while the old domain is still
computable — is what makes the attribution possible, so it belongs to Task 4
and not to the pin-regeneration commit.

The owner's standing direction on this class of change, given for the origin
shift during design, governs the movers: correct it, and re-pin the affected
metrics.

### 4.3 Interpolation equivalence

§3.4. Guards the one piece of numerical machinery this phase writes from
scratch.

### 4.4 Rejection and geometry-comparison behaviour

§2.2 specifies an ordered rejection contract, and §2.1 makes
`same_grid_geometry`'s *throwing* behaviour load-bearing for the SWIG helper.
Neither is exercised by controls 4.1–4.3, all of which feed valid grids.
Unreached error paths are how a validation contract becomes decorative, so
Task 1 lands one test per *reachable* branch, in
`tests/cpp/test_input_validation.cpp` beside the P1 validation tests it
matches in style. One branch — check 2 — has no reachable public state, and
the reason is given below rather than left as a gap.

**`get_grid_params` — one test per row of the §2.2 table except check 2**,
each asserting the exception *type* and that the message names the axis or
index the contract says it names:

| branch | fixture | expected |
|---|---|---|
| check 1 | a grid with `n_z == 1` | `GridError`, message names z and the dimension |
| check 2 | **none — no public state reaches it; see below** | `GridError`, message names the element index |
| check 3 | a grid returning a non-finite coordinate | `GridError`, message names the axis and the value |
| check 4 | a grid with off-axis leakage above 1e-4 Å | **`CellError`**, not `GridError`, message names the axis and the magnitude |
| check 5 | a grid whose nodes coincide on one axis | `GridError`, message names the axis and the derived spacing |

**Check 2 is defensive, and the spec says so rather than asking for a fixture
that does not exist.** `skewgrid.h:99` declares
`bool ElementToSpatialCoord(unsigned int, float&, float&, float&) const` and
documents no condition under which it returns `false`; the implementation is
closed. Probing 2026.1.0 for one found none reachable from the walk:

- Out-of-range elements are the only failure the Python binding surfaces
  (`IndexError: grid element index out of range` at `el >= GetSize()`), and
  the walk cannot produce one — `GetSize()` tracks `SetDim` exactly
  (`SetDim(4,4,4)` → `GetSize() == 64`), and the sampling counts passed to
  `SetUnitCell` are independent metadata that do not resize the grid, so
  `GetSize() == n_x · n_y · n_z` for the same dims the walk reads.
- A grid with dims but no unit cell still succeeds: `SetDim(3,3,3)` alone
  gives `HasUnitCell() == false`, `IsRegular() == true`, and
  `ElementToSpatialCoord(0)` returns `(-0.5, -0.5, -0.5)`.
- Check 1 has already rejected the degenerate 1×1×1 default before check 2
  runs.

So check 2 gets no row in the rejection suite. It stays in the implementation
regardless: dropping a `bool` return because today's build never returns
`false` is the P1 Task 14 failure mode, and the same discipline the padded-grid
recipe applies to `SetDim`/`SetUnitCell`/`SetMid` applies here. If a later
OpenEye release documents a false condition, this note is where the fixture
gets added.

**Ordering is asserted, not assumed.** One further test builds a grid that
fails checks 1 and 5 simultaneously and asserts the check-1 message, because
"the first failure throws" is a contract an implementation can satisfy
accidentally today and break silently later.

**`same_grid_geometry` — three cases**, because it has three outcomes and only
two of them are a return value:

- two grids with identical geometry → `true`;
- two valid grids with different geometry → `false`;
- a valid grid against a default-constructed 1×1×1 grid → **throws**
  `GridError` from check 1. This is the case §2.7 step 5 catches, so the test
  pins the behaviour that step's `try` exists to handle. A regression that
  turned this back into a `false` return would make step 5's catch dead code
  and reintroduce the silent-copy-failure bug it replaces.

Exit criterion 14 carries this suite.

### 4.5 An independent reference for the real assets

Controls 4.1–4.3 share a blind spot, and 4.4 does not close it: they confirm
the numbers on real maps *changed*, and that invalid input is refused, without
confirming the valid numbers changed to the right values. Closing that needs a
reference implementation that reads CCP4/MRC correctly and is not OpenEye.

`gemmi` is that reference. For each of the four real assets, the test asserts
that maptitude's per-axis spacing and unit cell match gemmi's, and that density
values agree over an explicitly defined block of nodes.

#### The density comparison contract

"Densities agree at a sample of node positions" is not a specification: the
same section establishes that the two readers disagree about dims on all four
assets and about node placement on one, so a test writer would have to invent
which of four possible correspondences to use. The contract is therefore given
by index, not by coordinate.

Let `NX, NY, NZ` be the CCP4 header's stored payload dimensions (file offset 0)
and `dims` be what `OEReadGrid` returns. The comparison runs over the **shared
payload block** `[0, NX) × [0, NY) × [0, NZ)` and nowhere else:

```
for (ix, iy, iz) in the sampled subset of [0,NX) x [0,NY) x [0,NZ):
    oe_el    = iz * dims_x * dims_y + iy * dims_x + ix        (§2.2)
    gemmi_el = gemmi.grid.get_value(ix, iy, iz)
    assert oe_values[oe_el] == gemmi_el          # exact float equality
```

Four properties of this contract, each load-bearing:

- **Index correspondence, not coordinate correspondence.** Both readers write
  the same stored planes into `(ix, iy, iz)`; only the *positions* they assign
  those planes differ, and position is checked separately below. Comparing by
  coordinate would fold the `ORIGIN` gap into the value check and make a
  failure unattributable.
- **Exact equality, not a tolerance.** §1.1's measurement established that the
  OpenEye read reproduces the stored payload bit-exactly on `1d26` and
  `390_emd` (`array_equal` true, max absolute difference 0.0). A tolerance
  here would hide a real resampling regression.
- **The appended closing planes are asserted separately, not compared to
  gemmi.** OpenEye returns `NX + 1` planes; plane `NX` has no counterpart in
  gemmi's array. Measured, it is a byte copy of plane 0 — the periodic image —
  so the test asserts `oe[NX, iy, iz] == oe[0, iy, iz]` on each axis, as a
  statement about OpenEye's reader convention rather than about density.
- **The `390_emd` node-origin offset is its own assertion, with the sign
  written out.** `oe_node0 == gemmi_node0 - ORIGIN`, where `ORIGIN` is the
  measured (145.825, 112.825, 120.517) from file offset 196 — OpenEye drops
  the record and places node 0 at the coordinate origin, so maptitude's node 0
  is *below* gemmi's by exactly `ORIGIN`.

The sampled subset is a fixed, deterministic stride over the block rather than
every node, because the assets run to hundreds of thousands of nodes and the
test is a correctness control, not a checksum. The stride and its seed are
literals in the test so a failure is reproducible.

**What the test must not assert is that dims and node positions match gemmi,
because on these assets they cannot — and the reason is a scope boundary, not
a defect this phase introduces.** Reading stays `OEReadGrid` (§1.3); only the
carrier changes. Measured on all five assets:

| asset | header `NX,NY,NZ` | header `MX,MY,MZ` | dims after read |
|---|---|---|---|
| `test_map.ccp4` | 21, 21, 21 | 42, 42, 42 | 21, 21, 21 |
| `1d26_2fofc.ccp4` | 48, 48, 24 | 48, 48, 24 | 49, 49, 25 |
| `340d_2fofc.ccp4` | 60, 60, 36 | 60, 60, 36 | 61, 61, 37 |
| `3q9g_2fofc.ccp4` | 36, 36, 60 | 36, 36, 60 | 37, 37, 61 |
| `390_emd_30342_A_z4.mrc` | 89, 81, 63 | 89, 81, 63 | 90, 82, 64 |

On all four real assets OpenEye returns `NX + 1` nodes per axis while gemmi
returns the `NX` planes the payload actually stores. So the test asserts the
**expected differences exactly**, which is a stronger check than equality
would be:

- `dims == gemmi_dims + 1` on every axis, for all four.
- On `390_emd_30342_A_z4.mrc`, `node0 == gemmi_node0 - ORIGIN`, with the
  measured offset (145.825, 112.825, 120.517) — OpenEye drops the `ORIGIN`
  record and places node 0 at the coordinate origin. On the other three,
  `ORIGIN` is absent and node 0 agrees.

Both assertions fail the day the map I/O phase replaces the reader, which is
the point: they are a precise, executable statement of what that phase owes,
not a tolerance that hides it. Each is labelled in the test as a known gap
with the phase that closes it.

All four assets, not just the three anisotropic ones.
`390_emd_30342_A_z4.mrc` is isotropic, so it exercises no anisotropy — but it
is the only asset carrying a nonzero `ORIGIN`, so it is the sole check on node
*placement* as distinct from node *spacing*.

`test_map.ccp4` is excluded from this control for a reason worth recording:
its `NX` (21) and `MX` (42) differ and its `NxSTART` is `(-10, -10, -10)`. It
is a sub-block of a larger sampled cell, not a whole one, and OpenEye returns
its 21 planes unchanged. It is the isotropic invariance fixture (§4.2), not a
faithfulness fixture.

This adds a test-only Python dependency. `gemmi` is not currently installed
(`mrcfile` is also absent; `numpy` 2.4.6 is present). It goes in the project
`.venv` and is appended to the existing `dev` optional-dependency group —
`pyproject.toml:32-33`, currently `dev = ["pytest>=7.0", "vrzn>=0.1.0"]`, the
project's only extra. No new `test` extra is created; a second group would
split the test dependencies across two names for no gain. `gemmi` never enters
`[project].dependencies` and is never installed into a global environment.

The test skips rather than fails when `gemmi` is absent, via
`pytest.importorskip("gemmi")`, which is the idiom the Python suite already
uses for `openeye.oechem` and `openeye.oegrid`
(`tests/python/test_grid_wrapper.py:17-18`). A missing optional test
dependency is a gap in coverage, not a defect in the library.

If `gemmi` proves unusable, the fallback is a hand-computed geometry fixture
derived from the CCP4 header arithmetic — weaker, because it re-derives
geometry with the same reasoning under test, and it would be recorded as a
known gap rather than presented as equivalent.

### 4.6 Pin regeneration

Pins are regenerated with `tests/cpp/generate_pins.cpp` **only after 4.1–4.5
are green**, in one dedicated commit whose diff is pin values and nothing
else — no source, no test logic, no documentation. That isolation is the
point: a reviewer reading the commit sees every number that moved and nothing
that could have moved it. The CHANGELOG entry and the `vrzn bump minor` that
records the same deltas therefore land in a **second** commit, immediately
after; Task 7 (§5.1) carries both. The pin commit's own message still
summarises which metrics moved, on which assets, and by how much.

Each moved pin is also **attributed**: named against the carrier switch itself
or against one of §1.1's seven deliberate corrections. A delta with no
attribution is the failure this control exists to catch — it means either a
cause the spec did not anticipate or a defect, and the two are
indistinguishable from the number alone. §4.2's shell-occupancy probe supplies
the attribution for the two causes that are otherwise hard to tell apart, the
narrowed domain and the closed far face, which is why the probe runs in Task 4
and not here.

Regenerating pins to make a red suite green — at any earlier point — defeats
every control above.

---

## 5. Sequencing

Seven tasks, ordered so each is testable before the next widens the blast
radius.

### 5.1 Task order

| # | Task | Risk tier | Why here |
|---|---|---|---|
| 1 | Per-axis `GridParams`; `get_grid_params` with its rejection contract (§2.2), `grid_node_origin`, `grid_bounds`, `grid_fractional_index`, `get_unit_cell`, `grid_contains` (§2.6.2), `same_grid_geometry` (§2.1); and §4.4's rejection suite — one test per *reachable* §2.2 branch, which is checks 1, 3, 4 and 5 and not check 2 (§4.4 excludes it as unreachable, so this is four tests, not five), plus the check-ordering assertion and the three `same_grid_geometry` cases | standard | Every later task consumes this geometry, and three of the five replacement helpers are named by the §2.6 inventory. The rejection tests belong here because §2.2's contract is this task's deliverable, not a downstream consequence of it |
| 2 | Maptitude-owned trilinear interpolation including the NaN guard (§3.2), equivalence tests, boundary tests, timing baseline; **and §3.4's `GUARD_SAMPLES` table in `tests/cpp/test_grid_ops.cpp`** — the fixed interior coordinates with `OEFloatGridLinearInterpolate`'s return captured at each, which is what the retained guard's equal region compares against once Task 3 removes that call | standard | Lands while `OEFloatGridLinearInterpolate` still exists to check against, and is the task that writes the guard — so the capture belongs here rather than with the task that later consumes it |
| 3 | Carrier switch in `Grid` / `GridOps`; the §2.6 sites in those two files; `Grid.h:43` docstring; `vector_to_grid` size check; padded-grid rebuild (§5.3) with its reproduction test; **reducing §3.4's equivalence guard to its retained isotropic form** — its equal region reading the `GUARD_SAMPLES` table Task 2 captured — since this task's switch removes the `OEFloatGridLinearInterpolate` call the guard compares against, and that table is what survives it (§3.4); the §2.6.4 `// OE-SCALARGRID-OK` marker on both of those deliberate `OEScalarGrid` lines; **and the 62 `tests/cpp` lines §2.6.4 assigns here**, `tests/cpp/fixtures.h` first | standard | Smallest surface that exercises the new type end to end. Its own tests convert with it: the non-explicit conversion (§2.6.4) means an unconverted fixture would let this task go green on a code path production never takes |
| 4 | Carrier switch in `DensityCalculator` / `Metric`; the §2.6 sites in those two files; the three decisions that land here — sampling counts and the Q-score step (§5.3) and the FFT sampling origin (§2.6.1); the §4.2 shell-occupancy probe; **and the 92 `tests/cpp` lines §2.6.4 assigns here, including all 26 in `tests/cpp/generate_pins.cpp`** | standard | The scoring paths, once the primitives are green. The pin generator converts here and not in Task 7, because Task 7 runs it — a generator still on `OEScalarGrid` would mint pins through the implicit conversion (§2.6.4) |
| 5 | SWIG forward declaration, type checker, typemaps, return-type helper, copy-helper recipe with its own `try`/`catch` on the post-copy check (§2.7); then the Python-surface migration §2.7 inventories by grid flow — **90 lines across 11 files**, moving `GetValue`/`SetValue`/`IsInGrid`/`GridIdxToElement`/the extents-box constructor onto the `GetValues`/`SetValues` write path, since `GetValues()` returns a list copy and cannot be mutated in place. Four of the eleven live outside `tests/`: `benchmarks/helpers.py` — the canonical loader `tests/python/test_validation.py` imports — plus `benchmarks/bench_fc_density.py`, `benchmarks/bench_scoring.py`, and the shipped docstring at `python/maptitude/__init__.py:15-16`. That docstring's `README.md` twin is a twelfth file, outside the `*.py` grep and migrating with it | **high** | Replicates P1 Task 14; isolated so a typemap failure is not mistaken for a scoring failure. The Python migration is not a coda to the typemap work — it is most of the task's file count, and no part of it fails at compile time. Three of its classes are not mechanical: the two subscript writes at `tests/python/test_maptitude.py:198-199` (no method name to grep for), the three midpoint setters at `benchmarks/helpers.py:94-96` (collapse onto `SetMid`), and the five `GetSpacing()` reads (§2.7) — which *survive* the switch and return a plausible scalar rather than failing, misleading on anisotropic input and merely fragile on isotropic |
| 6 | `gemmi` reference validation on all four real assets, including the two known-gap assertions (§4.5) | standard | Needs the whole stack switched to mean anything |
| 7 | **Audit** the `tests/cpp` sweep of §2.6.4 — the exit-criterion-13 grep, asserting that `git grep -n OEScalarGrid -- 'tests/cpp/*'` filtered through `/usr/bin/grep -v 'OE-SCALARGRID-OK'` prints nothing, and listing the marked survivors with their reasons for review; then regenerate pins, CHANGELOG, `vrzn bump minor` | standard | After 1–6 are green. The conversion itself happened in 3 and 4 (§2.6.4); what lands here is the assertion that it was complete. An unmarked hit is a defect in the task that wrote the line — §2.6.4 routes it, and Task 1 or Task 2 can be that task as readily as 3 or 4 — sent back there, not fixed here; the pin regeneration in this task is exactly why it must not also be doing migration work. §4.6 splits the recording work into two commits: the pin regeneration alone, then the CHANGELOG and version bump. It constrains only those two — the audit is a grep run against the tree, and lands a commit only if it leaves an artifact behind |

### 5.2 Mechanical isotropy sites

One spacing becomes three, no judgment required:

- `src/Grid.cpp:113,129-137,140-146` — `get_atom_grid_points` bounding box
- `src/DensityCalculator.cpp:225,234,243` — grid walk building x, y, z
- `src/GridOps.cpp:22` — a log line that becomes three numbers

The §2.6 inventory adds one more genuinely mechanical class and one that only
looks mechanical. The counts live in §2.6, not here.

- **Mechanical.** The 17 index-operator lines become `GetValues()` reads and
  writes with the pointer hoisted out of the loop (§2.6.3). Same values, same
  order; the only risk is a missed site, and a missed site does not compile.
- **Not mechanical, despite being a one-for-one textual substitution.** The 8
  `IsInGrid` sites become `grid_contains` (§2.6.2). The edit looks like the
  bullet above and is nothing like it: `grid_contains` narrows the accepted
  domain, and §2.6.2 measures that six of the eight sites change behaviour as
  a result. An earlier draft of this section said of both classes together
  "neither changes behaviour," which is true of one of them. These sites are
  tied to §4.2's shell-occupancy probe and the §4.6 repinning path, and they
  are not to be batched with the mechanical work in review.
- **Not mechanical, and does not pretend to be.** The 5 min-family sites
  (§2.6.1) — every one moves, and each is resolved in §2.6.1 or below.

### 5.3 Sites that are decisions, not substitutions

**`src/GridOps.cpp:200` — padded grid construction.** Currently
`new OESystem::OEScalarGrid(minmax, sp)`, an extents-box constructor with one
spacing. `OESkewGrid` has no such constructor — its only constructors are
default, copy, from `OESkewGridImpl`, from `OEScalarGrid`, and from
`OEFixedGrid<float>` (`skewgrid.h:35-39`). The grid must be built by setters,
and since none of that is obvious from the header, the recipe is given in
full. `minmax[0..2]` are the padded low corner and `minmax[3..5]` the padded
high corner, as computed at `:196-199`.

The recipe reproduces what `OEScalarGrid(minmax, sp)` actually does, which was
**measured, not read off the header** — the constructor's body is not in the
public headers, so the only way to know its convention is to build grids and
look. Three cases were probed, including one where the requested extent is not
an integer number of spacings:

| `minmax`, spacing | dims | `GetMid` | `GetXMin` | node 0 |
|---|---|---|---|---|
| `[0,0,0, 9,9,9]`, 1.0 | 10, 10, 10 | 4.5 | -0.5 | 0.0 |
| `[0,0,0, 9.5,9.5,9.5]`, 1.0 | 10, 10, 10 | 4.75 | -0.25 | **0.25** |
| `[-1.3,2.7,0.4, 8.2,11.1,5.9]`, 0.7 | 14, 12, 8 | 3.45, 6.90, 3.15 | -1.45 | **-1.10** |

```
gp   <- get_grid_params(grid)                  // source geometry, per axis
for each axis i:
    extent_i  = minmax[i+3] - minmax[i]
    n_i       = static_cast<unsigned>(extent_i / gp.spacing_i) + 1
    mid_i     = (minmax[i] + minmax[i+3]) / 2

padded = new OESkewGrid();
require(padded->SetDim(n_x, n_y, n_z));
require(padded->SetUnitCell(n_x * gp.x_spacing, n_y * gp.y_spacing,
                            n_z * gp.z_spacing, 90.0f, 90.0f, 90.0f,
                            n_x, n_y, n_z));
require(padded->SetMid(mid_x, mid_y, mid_z));
float* out = padded->GetValues();              // after SetDim, never before
```

Four things this pins down that prose did not:

- **The dim formula is `(unsigned)(extent / spacing) + 1`** — truncation, then
  `+1`. Reproduced exactly on all three probed cases, and it matches
  OpenEye's own extents-to-dims arithmetic in `OESetupGrid`
  (`oesystem/grid_util.h:105-107`). Using `round` or `ceil` would produce a
  differently sized grid than the code being replaced.
- **The midpoint is the requested-extent midpoint, `(min + max) / 2` — not
  derived from the node count.** An earlier draft of this section had it the
  other way, reasoning that since truncation makes the realized node span
  `(n_i - 1) · spacing_i` shorter than `extent_i`, the midpoint must be
  re-derived to keep node 0 at `minmax[i]`. The measurement says otherwise:
  row 2 above requests a low corner of 0.0 and gets node 0 at **0.25**, and
  row 3 requests -1.3 and gets -1.10. The constructor centres the node lattice
  on the requested box centre and lets the truncation slack fall symmetrically
  at both ends; node 0 is *not* at the requested low corner and never was.
  Copying the requested-midpoint convention is therefore both correct and the
  choice that leaves the padded grid's node positions unchanged on isotropic
  input, which is what the wrap arithmetic at `:211-218` was written against.
- **`SetUnitCell` needs sampling counts, and here they are the padded dims.**
  The padded grid is a scratch carrier for interpolated values, not a
  crystallographic map; its "cell" is just its own extent. This is the one
  place in the phase where the counts are known directly rather than derived.
- **Every setter returns `bool` and every return is checked.** `SetDim`,
  `SetUnitCell`, `SetMid` and `SetValues` all report failure this way, and the
  P1 Task 14 post-copy bug was precisely an ignored setter return. `require`
  above means: on `false`, delete the partially built grid and throw
  `GridError` naming the setter and its arguments.

`GetValues()` is called after `SetDim`, because it returns a pointer into
storage that `SetDim` sizes. The value loop at `:207-226` then writes `out[i]`
instead of `(*padded)[i]`.

A Task 3 test asserts the reproduction directly: for each of the three probed
cases, build an `OEScalarGrid` with the extents-box constructor and an
`OESkewGrid` with the recipe, and require equal dims, equal midpoints, and
equal node-0 positions. That test fails if either the truncation or the
midpoint convention is guessed rather than copied. Its `OEScalarGrid` is
deliberate and must survive the sweep, so Task 3 writes the §2.6.4
`// OE-SCALARGRID-OK` marker on that line in the same commit — otherwise
Task 7's audit reports the phase's own reference test as a missed conversion.

The `GetXMin` reads at `:140-142`, `:178-183` and `:202-204` are resolved in
§2.6.1 — `GetXMid()`, node bounds, and `grid_node_origin` respectively. They
are behaviour changes, not substitutions.

**`src/DensityCalculator.cpp:496-498` — sampling counts.** Computes
`nx = round(a / sp)`, `ny = round(b / sp)`, `nz = round(c / sp)`. This is
Codex round-1 finding B2, and it is live in shipped code rather than only in
the shelved map I/O spec: for `340d`, `43.18 / 0.6977778 = 61.882` rounds to
62, encoding a spacing of `43.18 / 62 = 0.6964516`, which is not the grid's
spacing on any axis.

An earlier draft of this spec resolved it by deleting the rounding, on the
premise that a skew grid carries the counts. **That premise is false, and it
is worth naming why, because it is the mistake the phase exists to stop
making.** `SetUnitCell` accepts `nx, ny, nz` (`skewgrid.h:59-61`), but
`GetUnitCell` returns six floats — `A, B, C, alpha, beta, gamma` — and
nothing else (`skewgrid.h:62-64`). The counts go in and cannot come back out.
Writing a value to an object is not the same as the object exposing it, and
the draft inferred the getter from the setter rather than reading for it.

**Resolution: per-axis rounding against the derived spacing.**
`n_i = round(edge_i / gp.spacing_i)`, where `gp.spacing_i` comes from §2.2 and
`edge_i` is the corresponding edge of **`pimpl_->cell`** — the `UnitCell` the
caller handed the constructor (`include/maptitude/DensityCalculator.h:119`),
already read at `src/DensityCalculator.cpp:352-354` as
`const double a = cell.a, b = cell.b, c = cell.c`. Only `sp` at `:355` changes;
`a`, `b` and `c` keep their source.

**`obs_grid.HasUnitCell()` is not consulted, and the omission is deliberate.**
An earlier draft of this paragraph said `edge_i` comes "from `GetUnitCell`",
which reads as the grid's cell and contradicts the shipped code. Three reasons
the constructor's cell stays authoritative:

- A skew grid's cell being *present* does not make it *crystallographic*. This
  phase creates a counter-example itself: the padded-grid recipe above calls
  `SetUnitCell(n_i * spacing_i, ..., 90, 90, 90)` because `SetUnitCell` is how
  you size a skew grid, and that cell is the padded box's own extent. A
  `Calculate` that read `edge_i` off the grid would silently compute structure
  factors against a padded extent.
- `pimpl_->cell` is a validated `UnitCell` (P1's cell validation and the
  orthorhombic guard both run on it); `GetUnitCell` returns six raw floats
  with neither check applied.
- The same `pimpl_->cell` already drives symmetry expansion and the whole
  structure-factor computation. Sourcing one of its six numbers from somewhere
  else would give the cell two authorities.

The map I/O phase is where the grid's cell becomes the caller's cell — its
`read_map` bundle hands back `.grid`, `.cell` and `.symops` together, so the
caller passes the map's own cell to this constructor explicitly. That is the
right layer for the join, and it needs no change here.

Task 4 pins the decision with two tests, because "ignored" is only a contract
if something fails when it stops being true: `Calculate` succeeds on an
`obs_grid` with `HasUnitCell()` false, and on an `obs_grid` whose cell
disagrees with the constructor's it produces the counts derived from the
constructor's. The first is the live hazard — `get_unit_cell` (§2.7) throws on
a cell-less grid, so an implementer who reaches for it here turns a working
call into an exception.

The rounding change itself was measured rather than argued. Against the CCP4
header's own `MX, MY, MZ` at file offset 28 — the file, not OpenEye's parse of
it, as the reference:

| asset | header MX, MY, MZ | `round(edge / GetSpacing())` | `round(edge / spacing_i)` |
|-------|-------------------|------------------------------|---------------------------|
| `tests/data/test_map.ccp4` | 42, 42, 42 | 42, 42, 42 | 42, 42, 42 |
| `tests/assets/mapq/1d26_2fofc.ccp4` | 48, 48, 24 | 48, 48, **27** | 48, 48, 24 |
| `tests/assets/mapq/340d_2fofc.ccp4` | 60, 60, 36 | **62, 62**, 36 | 60, 60, 36 |

Per-axis rounding reproduces the header exactly on all three assets. The
scalar path is wrong by 3 on `1d26` and by 2 on `340d`. It agrees only on the
isotropic fixture, which is why no pin ever caught it. The appendix subsection
"Sampling-count probe" carries the full probe output.

**Consistency tolerance: 1e-3, relative.** After rounding, the check at
`:503-512` becomes: reject with `GridError` when
`|edge_i / n_i - spacing_i| / spacing_i > 1e-3`, naming the axis, its edge,
its spacing, and the derived count. This catches a cell that genuinely does
not correspond to its sampling while tolerating float round-trip noise. The
measured margins on the three assets are all `<= 1.2e-6`, so 1e-3 leaves
three orders of magnitude of headroom — chosen for that headroom, not tuned
to the data. The existing `n_i < 1` rejection at `:503` stays; a zero or
negative count is a different failure from an inconsistent one and keeps its
own message.

Deriving the counts this way is a defect fix, and §4.2 classifies it: on
`test_map.ccp4` the derived spacing is bitwise identical to `GetSpacing()`
(§4.2), so the counts and every number downstream of them are unchanged
there. On the anisotropic assets the counts change, and any pin taken on
them moves — by design, toward the header.

**`src/Metric.cpp:588` and `:657` — Q-score radial step.** Computes
`step = min(grid_spacing, resolution / MIN_SHELLS)` with `MIN_SHELLS = 7`.
With three spacings, which one to use is a scoring decision. **Resolution: use
the minimum of the three.** It is the conservative choice, it reduces to
today's behaviour on isotropic grids, and it matches what the code already
received — OpenEye's resample picked the minimum axis spacing on read, so the
value reaching this line was already the per-axis minimum. Documented at the
call site and in the CHANGELOG, because it moves Q-score numbers on
anisotropic maps.

### 5.4 Interaction with the map I/O phase

That phase is rewritten against this carrier rather than patched. Its header
analysis, origin policy, and asset inventory carry over. Round-1 findings B2,
B3 and B4 are resolved by this phase; B1, B5, B6 and B7 remain open against
the rewrite.

---

## 6. Exit criteria

1. `ctest` green. Baseline at the phase start is 239/239.
2. `pytest` green. Baseline at the phase start is 114 passed.
3. Tier 1 analytic tests pass **without pin regeneration** (§4.1).
4. Every metric on `tests/data/test_map.ccp4` whose shell-occupancy probe
   reports **zero** in both the outer-shell and far-face buckets is
   bit-unchanged (§4.2). Metrics with a nonzero count in either bucket are
   re-pinned with the move recorded and the bucket named, not asserted
   unchanged.
5. Interpolation matches `OEFloatGridLinearInterpolate` to float epsilon on
   isotropic grids **over the domain where OpenEye interpolates**
   (`floor(f_i) + 1 < n_i` on all three axes), and differs from it exactly at
   the closed far face, where OpenEye returns `default_value` and maptitude
   returns the clamped boundary-cell blend. The difference half is pinned on
   **all three far-face geometries** — corner, face, edge (§3.4) — not on a
   corner sample alone. Both halves land in Task 2, against the live OpenEye
   call, together with the `GUARD_SAMPLES` table that captures that call's
   returns at fixed interior coordinates; when the carrier switch removes the
   call, Task 3 reduces the test to its retained isotropic form — the equal
   region against that table, the far face against the blends the test
   computes for itself (§3.4). Two earlier drafts of this
   criterion were false: the first omitted the domain scope, the second said
   maptitude returns "the node value," which holds only at the far corner.
6. For each of `1d26`, `340d`, `3q9g`, `390_emd_30342_A_z4`: maptitude's
   per-axis spacing and unit cell match `gemmi`; densities match `gemmi`
   **exactly, by index, over the shared `[0,NX) × [0,NY) × [0,NZ)` payload
   block** (§4.5); the appended closing plane on each axis equals plane 0 of
   that axis; and the two reader gaps are asserted exactly rather than
   tolerated — `dims == gemmi_dims + 1` on every axis, and on
   `390_emd_30342_A_z4` `oe_node0 == gemmi_node0 - ORIGIN` with the measured
   (145.825, 112.825, 120.517). An earlier draft required
   `dims - 1 == MX, MY, MZ`; that is already true at the phase start on all
   four and false on `test_map.ccp4`, so it certified nothing.
7. `git grep "GetSpacing()" -- src/ include/` returns nothing (§2.1).
8. `git grep "AsRegularGrid" -- src/ include/ swig/` returns nothing (§2.1).
9. No `OEScalarGrid` remains in a maptitude public signature, and the
   `OEScalarGrid` type checker, return-type helper and typemap instantiations
   are deleted from `swig/maptitude.i` (§2.7). Its only admitted use is as a
   source for the `OESkewGrid(const OEScalarGrid&)` conversion in tests.
10. `wrap_and_pad_grid`'s padding decision is re-pinned, not asserted
    unchanged. **Both** edges of the padding test move up by **half** a
    spacing on every grid, isotropic included (§2.6.1, §4.2) — the low edge
    from `GetXMin()` to `GetXMin() + s/2` and the high edge from
    `GetXMin() + (n-1)s` to `GetXMin() + s/2 + (n-1)s`. An earlier draft of
    this criterion said the high edge moves by a full spacing and named only
    the high edge; both halves are wrong, and the second matters more than the
    first, because the two edges push `needs_pad` in opposite directions. A
    higher `grid_xmax` makes `max_x + padding > grid_xmax` *less* likely, so
    the high edge can flip `needs_pad` from true to false; a higher
    `grid_xmin` makes `min_x - padding < grid_xmin` *more* likely, so the low
    edge can flip it from false to true (`src/GridOps.cpp:178-191`). Both
    directions are in scope for the re-pin. The
    criterion is that the new decision is derived from the node bounds
    `[origin_i, origin_i + (n_i - 1) * spacing_i]`, that each flipped case is
    named in the CHANGELOG with its before and after, and that the grid a
    still-padding case produces **reproduces `OEScalarGrid(minmax, sp)`
    exactly** — equal dims, equal midpoints, equal node-0 positions — on all
    three §5.3 probe cases, the non-integral-extent case included. An earlier
    draft of this criterion required node 0 *at* the requested low corner.
    §5.3's measurement refutes that: a requested low corner of 0.0 with
    spacing 1.0 puts node 0 at 0.25, because the constructor centres the node
    lattice on the requested box centre and lets the truncation slack fall at
    both ends. Reproducing the constructor is the goal; the low corner is not
    where node 0 ever was.
11. A Python round trip constructs a grid, passes it through a maptitude
    function returning `OESkewGrid*`, and reads values back without a double
    free (P1 Task 14 regression), under Guard Malloc:

    ```bash
    DYLD_INSERT_LIBRARIES=/usr/lib/libgmalloc.dylib \
      .venv/bin/python -m pytest tests/python/test_grid_wrapper.py -q
    ```

    Guard Malloc places every allocation on its own page and unmaps the page
    on free, so a cross-allocator or repeated free faults immediately rather
    than corrupting the heap quietly. The command above is the existing P1
    Task 14 test file; the phase extends it to the `OESkewGrid` path rather
    than adding a new one. Verified to run clean at the phase start (6 passed,
    0.16s), so a failure under it is a real regression and not a pre-existing
    condition of the harness.
12. The CHANGELOG records: per-axis `GridParams`, the `OESkewGrid` carrier,
    the full Python value-access break table of §2.7 — subscripting,
    `GetValue`/`SetValue`/`SetAll`, `IsInGrid`, the index/coordinate maps, the
    box-geometry family, the per-axis midpoint setters, and the extents-box
    constructor, with the `SetValues(OEFloatArray, int)` replacement path —
    plus the one break that is not a vanished method: `GetSpacing()` survives
    and returns one scalar where there are now three spacings — right on an
    isotropic map, wrong and silent on an anisotropic one — so downstream code
    reading it off a grid bound for maptitude has to derive three spacings
    instead (§2.7). It also
    records removal of the implicit `OEScalarGrid` argument conversion and
    each of §1.1's seven deliberate corrections by name — the Q-score step
    resolution, the narrowed in-grid domain (§2.6.2), the closed-far-face
    interpolation change (§3.2), the FFT sampling origin (§2.6.1), the
    per-axis FFT sampling counts (§5.3), `wrap_and_pad_grid`'s padding
    decision (§2.6.1), and the periodic wrap-origin shift (§3.3) — and every
    pin that moved, attributed to one of them or to the carrier switch itself.
13. **The C++ test sweep is closed by grep, not by the build** (§2.6.4).
    `git grep -n OEScalarGrid -- 'tests/cpp/*'` filtered through
    `/usr/bin/grep -v 'OE-SCALARGRID-OK'` prints nothing: every surviving line
    carries the §2.6.4 marker comment naming why it is deliberate. The
    command is `-n`: `-c` gives per-file counts, which cannot identify a line
    and cannot detect an unmarked line substituted for a marked one in the
    same file. Four survivors are expected, all §3.4's equivalence guard in
    its retained form: `tests/cpp/test_interpolation.cpp:49`, `:51`, `:518`
    and `:582`, each marked "the guard's OpenEye arm" or "the OpenEye arm of
    the comparison". An earlier draft of this criterion expected two and
    named §5.3's padded-grid reproduction test as one of them; that test was
    given up when Task 3 changed the dim rule from truncate to ceil, so it
    contributes no survivor. Task 7 lists
    every marked line with its reason so review can judge the rest; the
    filtered grep proves the marker is present, not that the reason is sound.
    Every other line in `tests/cpp` is converted to explicit
    `OESkewGrid` construction. The criterion exists because
    `OESkewGrid(const OEScalarGrid&)` is non-explicit
    (`oegrid/skewgrid.h:38`), so an unconverted by-value or by-`const&`
    argument site compiles and passes while exercising a conversion the
    production path never performs.
14. **Every reachable branch of the §2.2 rejection contract has a test that
    reaches it** (§4.4): one per table row asserting the exception type and
    the named axis or index, one asserting first-failure ordering on a grid
    that fails two checks, and three for `same_grid_geometry` covering `true`,
    `false`, and the throw against a default-constructed grid that §2.7 step 5
    catches. Check 2 is the one exception and is excluded by name: §4.4
    records that no public grid state reaches it in 2026.1.0, so the criterion
    is four rejection tests, not five. "Reachable" is doing real work in this
    sentence — an untestable branch is declared, not quietly dropped.
15. Version bumped with `vrzn bump minor -y`.

---

## 7. Risks

**SWIG typemaps reintroducing the P1 Task 14 double free.** The highest risk in
the phase, and the reason Task 5 is tiered high. Mitigation: §2.7 specifies the
copy-assign discipline as a numbered recipe, including the post-copy validation
the current helper performs with `OEGridSameGeometry` and must perform with
`same_grid_geometry` instead; exit criterion 11 tests for the regression
directly, under Guard Malloc.

**The switch is wide** — roughly 30 files reference `OEScalarGrid`, led by
`swig/maptitude.i` (42 occurrences on 40 lines; the other counts here are
unambiguous, one per line), `tests/cpp/generate_pins.cpp` (26),
`tests/cpp/test_grid_ops.cpp` (23), `tests/cpp/test_metric_characterization.cpp`
(22), `tests/cpp/test_metric_analytic.cpp` (21). Mitigation: the isotropic
invariance control (§4.2) turns "did the switch break something" into a
mechanical check.

**Silent isotropy assumptions outside the nine measured sites.** The grep
covered `GetSpacing()` and `gp.spacing`; an assumption expressed some other way
would not appear. Mitigation: exit criteria 7 and 8 are greps that must come
back empty, and §4.2 catches behavioural drift the greps miss.

**Float-to-double boundary.** `OESkewGrid` stores geometry as `float` and
spacing is now *derived* rather than read back, so rounding enters where it
previously did not. The §2.2 walk averages over `n_i - 1` intervals to limit
it. Tolerances are stated where they matter: `1e-4` Å for the orthogonality
guard, float epsilon for interpolation equivalence.

**`gemmi` may not be installable or may disagree for reasons unrelated to this
phase.** Mitigation: the §4.5 fallback, recorded as a known gap rather than
silently dropped.

**Pin regeneration hiding a real defect.** Mitigation: §4.6 forbids
regeneration until controls 4.1–4.5 are green, and confines it to one commit
whose diff is pin values and nothing else.

---

## Appendix: measurements behind this document

Every quantitative claim above about OpenEye's observed behaviour was measured
in this repository against OpenEye 2026.1.0, not inferred from documentation.
The tolerances (`1e-4` Å for orthogonality, float epsilon for interpolation
equivalence) are chosen, not measured; the measurements below establish only
that the observed deviations sit well inside them.

| claim | how it was established |
|---|---|
| `OEScalarGrid` resamples anisotropic maps; OE picks the minimum axis spacing | Header parse vs `OEReadGrid` geometry, all five assets (§1.1 table) |
| `OESkewGrid` reproduces the stored payload bit-exactly, and `GetSpaceGroup() == ISPG` | Five assets; `np.array_equal` on the first `NX·NY·NZ` values vs the raw payload, max abs diff 0.0 |
| The extra plane OpenEye appends is the periodic image of plane 0, copied not interpolated | `1d26` and `390_emd`: appended x-plane `array_equal` to plane 0 |
| `test_map.ccp4` is identical under both carriers | Dims, spacing, element 0, all 9261 values |
| Element order is x-fastest | `ElementToGridIdx` on three grids; corroborated by `src/Grid.cpp:150` and `tests/cpp/test_grid_io.cpp:39-59` |
| `cell_i / (dim_i - 1)` is unsafe | Constructed grid, dims 10³, cell 30/30/20, counts 30/30/16: formula gives (3.333, 3.333, 2.222) vs true (1.0, 1.0, 1.25) |
| Axis-pure node walk recovers per-axis spacing exactly | Per-grid, three grids; see the walk table below |
| Off-axis leakage is zero on orthorhombic grids | 0 or ~1e-16 Å on all three grids probed |
| `GetXMin == GetXMid - n*s/2`; `elem0 == GetXMid - (n-1)*s/2` | Exact on three grids |
| `390_emd_30342_A_z4.mrc` grows a closing plane and loses its `ORIGIN` | See the placement measurement below |
| `OESkewGrid` copy is deep and carries cell, space group, title, mid, values | Copy-construct then mutate the copy; source unchanged |
| `openeye.oegrid.OESkewGrid()` is default-constructible | Returns 1×1×1, no cell, no space group |
| No OE interpolation entry point accepts `OESkewGrid` | Signature review of the `oegrid` headers |
| `AsRegularGrid()` collapses to one spacing | `1d26`: preserves dims and values, loses the z anisotropy |
| Interpolation has exactly four chokepoints | `git grep OEFloatGridLinearInterpolate -- src/ include/` |
| `GetXMin` family: 15 calls in 5 logical sites, no `GetXMax` calls | `git grep "GetXMin\|GetYMin\|GetZMin\|GetXMax\|GetYMax\|GetZMax" -- src include swig`; inventoried in §2.6.1. Widening the same grep to `tests/cpp` adds one further site, `tests/cpp/test_grid_ops.cpp:243`, which §2.6 excludes by scope. Test code is inventoried separately in §2.6.4, converted file by file in Tasks 3 and 4, and audited by grep in Task 7, because the non-explicit conversion means it does *not* all migrate by compiler error |
| `IsInGrid`: 8 call sites; index-operator access: 17 lines carrying 19 subscripts | Same grep form and scope; inventoried in §2.6.2 and §2.6.3. The two double-subscript lines are `src/GridOps.cpp:29` and `:88` |
| `OESkewGrid` exposes no counts getter, no `IsInGrid`, no `operator[]`, no `GridIdxToElement`, and no extents-box constructor | Full read of the class, `oegrid/skewgrid.h:29-122` |
| `OELinearInterpolate` returns `outside_grid_val` on the **closed** far face, not any value derived from the grid | `oesystem/grid_util.h:207-211` plus a 4³ isotropic probe: `f = 2.999999` → 2.9999990, `f = 3.0` → the supplied default. Also confirms the outer shell was never extrapolated |
| `OESkewGrid(const OEScalarGrid&)` is **non-explicit**, as is `operator=(const OEScalarGrid&)` | `oegrid/skewgrid.h:38,44`. This is why §2.6's test-code boundary cannot rest on compiler errors alone |
| The Python `OESkewGrid` surface loses far more than subscripting, and `GetValues()` returns a list copy | `set(dir(OEScalarGrid)) - set(dir(OESkewGrid))`; mutating the returned list leaves the grid unchanged. Full table in §2.7 |
| A default-constructed `OESkewGrid` is 1×1×1 with `HasUnitCell() == false` | Direct construction; this is the state a silently failed `operator=` leaves, and the reason §2.7 step 5 needs its own catch |
| The Python construct/write path works as §2.7 states | `SetDim`, `SetUnitCell`, `SetMid`, `SetValues(OEFloatArray, n)` all returned `True` on a 3³ grid; readback matched |
| B2's rounding is live in shipped code, and per-axis rounding fixes it | `src/DensityCalculator.cpp:496-498`; see the sampling-count probe below |
| `OEScalarGrid(minmax, sp)` uses `(unsigned)(extent/sp)+1` dims and the **requested-extent** midpoint, so node 0 is not at the requested low corner | Three constructed cases, §5.3 table; the constructor body is not in the public headers, so this had to be probed |
| `gemmi` and `mrcfile` absent; `numpy` 2.4.6 present | Import probe in the project `.venv` |

### Per-axis node walk

Walking `ElementToSpatialCoord` along each axis and dividing by `n_i - 1`,
against the spacings implied by the file header (`cell / MX,MY,MZ`):

| asset | walk-derived (x, y, z) | file-implied (x, y, z) |
|---|---|---|
| `test_map.ccp4` | 0.5, 0.5, 0.5 | 0.5, 0.5, 0.5 |
| `1d26_2fofc.ccp4` | 0.902083317, 0.902083317, 1.021666606 | 0.9020833, 0.9020833, 1.0216667 |
| `340d_2fofc.ccp4` | 0.719666, 0.719666, 0.697778 | 0.7196667, 0.7196667, 0.6977778 |

`340d` is the case that shows `GetSpacing()` is not merely a lossy summary but
an arbitrary one: it returns 0.6977778, the *z* spacing, while x and y are
0.7196667. There is no axis-independent reading under which that scalar is
correct.

### Sampling-count probe

`/private/tmp/claude-502/skew_spacing_identity_probe.py`. Reads each asset with
`OEReadGrid` into an `OESkewGrid`, derives per-axis spacing by the node walk,
compares the float bit patterns against `GetSpacing()`, and reads the cell
(offset 40), angles (offset 52) and `MX, MY, MZ` (offset 28) straight out of
the CCP4 header — the file as the reference, not OpenEye's parse of it.

Two results, both used in §5.3 and §4.2:

- **Bitwise identity on the isotropic fixture.** On `test_map.ccp4` the
  derived spacing equals `GetSpacing()` in all bits on all three axes
  (`0x3f000000`). Substituting the derived value there is not
  "close enough" — it is the same float, so every number downstream of it is
  unchanged by construction rather than by tolerance.
- **Per-axis rounding reproduces the header.** The table in §5.3, whose
  largest consistency residual across the three assets is `1.2e-6` relative.

The probe also confirms, on a constructed grid with dims 10³, cell 30/30/20
and counts 30/30/16, that the counts handed to `SetUnitCell` have no
corresponding getter — the measurement that killed the earlier "the rounding
is deleted" resolution.

### `390_emd_30342_A_z4.mrc` placement

Header vs. what `OEReadGrid` produces, for the one asset that is isotropic and
still unfaithful:

| quantity | file header | after `OEReadGrid` |
|---|---|---|
| `NX, NY, NZ` (offset 0) / dims | 89, 81, 63 | 90, 82, 64 |
| `MX, MY, MZ` (offset 28) | 89, 81, 63 | — |
| cell `a, b, c` (offset 40) | 99.0570, 90.1530, 70.1190 | — |
| spacing | 1.1130 isotropic | 1.1130 |
| `NxSTART` (offset 16) | 0, 0, 0 | — |
| `ORIGIN` (offset 196) | 145.8250, 112.8250, 120.5170 | not applied |
| node 0 | 145.8250, 112.8250, 120.5170 | 3.1e-14, 1.3e-14, 0.0 |

Node 0 lands at the coordinate origin to within float noise, so the placement
error is exactly the `ORIGIN` vector: 145.8 Å on x, 112.8 Å on y, 120.5 Å on
z. The record is not misapplied or partially applied — it is dropped. (The
body's `-0.5565` figure is the resulting *box* min, `node 0 - spacing / 2`.)

The closing plane is a separate effect with a separate cause, and it is the
milder of the two. `MX, MY, MZ` equal `NX, NY, NZ` here, and OpenEye treats
the cell as spanning `MX` node *intervals*, so it needs `MX + 1` nodes and
appends one per axis. The appended plane is a byte copy of plane 0, not an
interpolation — measured `array_equal` on both `1d26` and this asset — so no
interior value is manufactured. On a periodic crystallographic map that is the
correct closing convention. On an EMDB map, which is not periodic, it
fabricates a face; either way it is a *reader* convention, out of scope here
(§1.3) and asserted as a known gap by §4.5.

The dropped `ORIGIN` is the defect that matters, and it is this asset alone
that carries one. This asset is in §4.5's reference check for both reasons.
