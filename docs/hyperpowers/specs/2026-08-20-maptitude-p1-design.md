# Maptitude Remediation Phase 1: Build, Test Harness, and Safety

Date: 2026-08-20
Status: Approved design, pending implementation plan
Phase: 1 of 6

## Context

An audit of the maptitude library produced roughly forty findings across
correctness, performance, robustness, code quality, and metric coverage. The
remediation is decomposed into six sequenced phases, each with its own spec,
plan, and implementation cycle. This document specifies Phase 1 only.

Governing decisions made before this design, which constrain everything below:

- **Compatibility budget:** free rein. The project is pre-1.0. Breaking the API,
  deleting types outright, raising on previously-silent inputs, and shifting
  scores are all permitted. No shims, no deprecation layers, no dual code paths.
  Breaking changes are recorded in a CHANGELOG and carried by a minor version
  bump.
- **OpenEye target:** 2026.1.0 everywhere -- local CMake configuration, CI pin,
  and the `pyproject.toml` dependency floor.
- **Standing principle:** leverage the OpenEye Toolkits rather than
  reimplementing what they already provide.
- **Approach:** OE contraction. Delegate to OpenEye wherever it supplies the
  capability, with substitutions distributed across phases according to whether
  they change numeric output.

Line numbers in this document are accurate as of commit `5848b0d` and will
drift as the work proceeds. They are navigational aids, not identifiers.

## 1. Scope and Invariants

Phase 1 delivers four things:

1. A library that builds from a clean checkout against OpenEye 2026.1.0.
2. C++ tests that actually run in CI.
3. A fixture harness that makes the currently untested core safe to change.
4. No undefined behavior, memory errors, or unvalidated pointer reads.

### 1.1 The neutrality invariant

**No valid input produces a different number after Phase 1 than it does today.**

This is enforced mechanically by characterization pin tests (Section 3.2), not
asserted by inspection. Pins are generated against the unmodified library before
any fix is applied.

Phase 1 does change behavior for *invalid* input. Inputs that today are silently
accepted and produce meaningless results will raise. This is the intended
outcome, not a violation of the invariant.

### 1.2 Documented exceptions to the invariant

Four changes move behavior for input that is arguably valid. Each is listed here
so that a failing pin can be matched against an intended change rather than
investigated as a regression.

| Change | Nature of the exception |
|---|---|
| Non-orthorhombic cell rejection | **Valid-domain rejection.** Monoclinic and triclinic cells are legitimate crystallographic input. They produce numbers today -- wrong ones, from an orthorhombic-only `s2` -- and will raise after Phase 1. Real support is Phase 4 (Section 4.3) |
| `wrap_and_pad_grid` nullptr disambiguation | Return-contract change: `nullptr` currently conflates "no atoms" with "no padding needed" |
| `coverage` sigma sentinel | Numeric change in one rare combination (Section 4.4) |
| `OEGridSameGeometry` adoption | Stricter acceptance: exact float equality on spacing versus today's 1e-6 tolerance (Section 4.3) |

The first is the most consequential and deserves to be stated plainly rather
than filed under validation: Phase 1 **narrows the supported input domain**.
A user scoring a monoclinic structure today gets a silently wrong answer; after
Phase 1 they get an error until Phase 4 lands. That is the correct trade, but it
is a capability regression, not merely a tightened guard, and the CHANGELOG must
say so in those terms.

### 1.3 Explicitly out of scope

Deferred to later phases, and not to be addressed opportunistically:

- All nine correctness bugs identified in the audit.
- The consolidation refactor of duplicated scoring logic.
- Real non-orthogonal cell support via `OESkewGrid`.
- Interpolation, normalization, and masking substitutions
  (`OEQuadraticInterpolationAndDerivatives`, `OESigmaNormalizeGrid`,
  `OEMaskGridByCoordsAndRadii`).
- Map I/O as public API surface.
- All performance work.
- All new metrics.

If Phase 1 makes a metric more accurate, something has gone wrong.

## 2. Build and CI

### 2.1 Local build

`build/CMakeCache.txt` holds an `OPENEYE_ROOT` pointing at a 2025.2.1
installation that no longer exists on this machine; only 2025.2.3 and 2026.1.0
are present. The configured build therefore fails with
`fatal error: 'oegrid.h' file not found`. This is a pre-existing environment
fault, not a code defect.

**Deleting the cache is not sufficient.** `CMakePresets.json:13-14` seeds the
same fault on every fresh configure, and is wrong in two ways:

```json
"OPENEYE_ROOT": "/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal",
"Python3_EXECUTABLE": "/Users/johnss51/Applications/miniforge3/envs/main/bin/python"
```

The OpenEye root points at the removed 2025.2.1 tree, and the Python path points
into a `miniforge3` installation that no longer exists -- the toolchain moved to
micromamba. Both must be updated, and the preset is a committed file, so the
correct fix is to make these paths configurable (cache variables with sensible
defaults, or documented `-D` overrides) rather than to substitute one developer's
absolute paths for another's.

Delete the stale cache, correct the preset, and reconfigure against 2026.1.0.
Nothing else in Phase 1 can be verified until this holds.

### 2.2 Dependency floor

`pyproject.toml:26` declares `openeye-toolkits>=2025.2`. Raise to
`openeye-toolkits>=2026.1`.

**`_check_openeye_version()` is live for the shipped wheels, and this matters.**
The function (`python/maptitude/__init__.py:257`, called at `:566`) is a
build-versus-runtime consistency check that early-returns when
`OPENEYE_LIBRARY_TYPE != 'SHARED'`. Linkage is *not* static across the board:

| Build | `OPENEYE_USE_SHARED` | Check active? |
|---|---|---|
| Wheels, Linux and macOS | `ON` (`pyproject.toml:44`; `scripts/build_python.py:417`) | **yes** |
| Wheels, Windows | `OFF` (`scripts/build_python.py:417`) | no |
| Stale local `build/` cache | `OFF` | no |

Only Windows and the stale local cache link statically. The Linux and macOS
wheels -- the ones most users install -- link shared and run the check, which
compares the build-time OpenEye major.minor against the installed
`openeye-toolkits` package.

The consequence for sequencing: the CI SDK bump (Section 2.3) and the
`pyproject.toml` floor must land **together**. Raising the SDK to 2026.1 while
leaving the floor at 2025.2 produces wheels built against 2026.1 that warn or
fail at import for any user on a 2025.2 package. Verifying that a built wheel's
`_build_info.OPENEYE_BUILD_VERSION` reads 2026.1 is part of this work.

### 2.3 CI OpenEye pin

Raising `OPENEYE_VERSION` alone is **not** enough. The SDK tarball names are
hardcoded independently of that variable, so a partial bump leaves CI compiling
against the 2025.2.1 SDK while claiming 2026.1.0. Every selector below must move
together:

| Location | Current value |
|---|---|
| `build-wheels.yml:10` | `OPENEYE_VERSION: "2025.2.1"` (env) |
| `:24` | `OpenEye-toolkits-2025.2.1-redhat-RHEL8-g++8.5-x64.tar.gz` |
| `:32` | `OpenEye-toolkits-2025.2.1-Ubuntu-22.04-g++11.11-aarch64.tar.gz` |
| `:205` | `OpenEye-toolkits-2025.2.1-macOS-14.8-clang++16-universal.tar.gz` |
| `:314`, `:344` | `vars.OPENEYE_VERSION`, `vars.SDK_WINDOWS`, `vars.SDK_BUCKET` |

The three tarball names should be derived from `env.OPENEYE_VERSION` rather than
repeated as literals, so that this class of drift cannot recur.

**Owner action, outside a code change:** `vars.OPENEYE_VERSION` and
`vars.SDK_WINDOWS` are GitHub repository variables set through the web UI. The
Windows job reads those instead of the `env` value, so it will silently remain on
the old toolkit until they are updated by hand. Their current values cannot be
read from the repository and were not verified during review.

Add a CI step that echoes the resolved SDK version and the installed
`openeye-toolkits` package version, and fails if either does not begin with
`2026.1`. Without it, the next partial bump is undetectable from a green build.

### 2.4 C++ tests in CI

`tests/cpp/CMakeLists.txt` builds a `maptitude_tests` executable from eight test
files, links GoogleTest v1.15.2, and registers cases via `gtest_discover_tests`.
None of it runs in CI. The wheel workflow invokes `pytest tests/python/ -v -s`
at `:141`, `:243`, and `:409` and never invokes `ctest`. The cause is
`pyproject.toml:34`, `build.targets = ["maptitude_python"]`, which scopes the
scikit-build-core build to the extension module alone -- `maptitude_tests` is
never compiled in any wheel job.

Add a dedicated Linux CI job that configures CMake directly with
`MAPTITUDE_BUILD_TESTS=ON`, builds, and runs `ctest --output-on-failure`. A
separate job rather than a change to the wheel jobs, because the wheel jobs
should keep building only what ships.

### 2.5 Version management

`vrzn.toml` already carries a `swig/maptitude.i` entry of type `c-define` with
prefix `MAPTITUDE`, covering `MAPTITUDE_VERSION_MAJOR/MINOR/PATCH` at `:436-438`.
Those are correct at 0.2.4.

A second, unmanaged version string exists at `swig/maptitude.i:1054`:
`__version__ = "0.1.4"`, inside the `%pythoncode` block. It is stale by three
releases. Add a second `[[locations]]` entry for the same file of type
`python-dunder`. Two entries for one file is an established pattern in this
config -- `python/maptitude/__init__.py` already has two.

Phase 1 closes with `vrzn bump minor -y` (0.2.4 to 0.3.0) and a CHANGELOG entry
recording the breaking changes.

## 3. Test Architecture

The core scoring and density-calculation code is 1,363 lines with no C++ test
coverage. `src/DensityCalculator.cpp` alone is 628 lines with zero tests. Three
tiers address this, with distinct lifetimes.

### 3.1 Tier 1: Analytic property tests (permanent)

A shared `tests/cpp/fixtures.h` providing:

| Builder | Purpose |
|---|---|
| `MakeAtomMol` | Minimal molecule at controlled coordinates |
| `MakeGaussianGrid` | Analytic density with known peak and integral |
| `MakeUniformGrid` | Constant field; degenerate-variance edge cases |
| `MakeRampGrid` | Linear field; interpolation and gradient checks |
| `MakeNegatedPair` | Grid and its negation; RSCC must be exactly -1 |

**Builders return a fresh molecule per call.** `PrepareStructure`
(`src/Metric.cpp:88-93`) mutates the molecule it is given. A shared fixture
instance would make test outcomes order-dependent.

These encode properties that must hold regardless of implementation. The exit
criterion requires one for each of the five metrics, so each is named here rather
than left to the implementer:

| Metric | Analytic property |
|---|---|
| RSCC | 1 against itself; exactly -1 against its negation; invariant under an affine rescale `a*rho + b` for `a > 0` |
| RSR | 0 for identical grids; symmetric in its two arguments |
| Coverage | 0 or 1 for a uniform grid, per the threshold; monotonic non-increasing in `sigma` |
| Q-score | 1 when the grid *is* the reference Gaussian the scorer compares against -- same center, and width equal to `QScoreOptions::GetSigma()` |
| EDIAm | Monotonic non-decreasing in the level of a uniform grid; output within its documented bounds |

The Q-score and EDIAm properties are deliberately weaker than the RSCC and RSR
identities. Q-score's is a definitional round-trip rather than an independent
derivation, and EDIAm's is monotonicity plus a range check rather than a fixed
value. Neither metric has a closed-form value on a synthetic grid that can be
asserted without reimplementing the metric inside the test, which would prove
nothing. For these two, the characterization pins carry most of the regression
weight; the analytic tests catch gross breakage only. Stating this openly is
better than implying five equally strong tests.

These outlive every phase.

### 3.2 Tier 2: Characterization pins (deliberately temporary)

`tests/cpp/test_metric_characterization.cpp` and
`tests/cpp/test_density_calculator_characterization.cpp`. These record what the
library currently computes, with no claim that the values are correct. Their sole
purpose is to prove that Phase 1's changes are numerically neutral.

Tolerances:

- Metrics (no FFT in the path): relative 1e-12.
- `fc_density`: relative 1e-6. FFTW uses `FFTW_ESTIMATE` at all five plan sites
  (`src/DensityCalculator.cpp:407, 438, 463, 489, 573`), and the sole OpenMP
  region (`:348`) writes per-element with thread-local accumulators and performs
  no cross-thread reduction. Output is therefore deterministic for a fixed build,
  but not bit-stable across compilers or OpenMP configurations.

Pins are generated in step 2 of the sequence (Section 6) and deleted or replaced
in the phase that fixes the underlying correctness bugs. They are a scaffold.
Committing them without that intent would freeze known-wrong values into the
suite.

### 3.3 Tier 3: Real-data smoke test

One small CCP4 map committed under `tests/data/`, loaded with `OEReadGrid`
(`OEGridFileType::CCP4 = 3`). A 40-cubed float32 map is roughly 256 KB, which is
acceptable to version.

This is a **C++** test under `tests/cpp/`, so that it runs under the new `ctest`
job (Section 2.4) rather than only in the Python wheel jobs. The test target
already links the OpenEye libraries through the `maptitude` target; if grid I/O
proves to live in a component not currently linked, that link dependency is part
of this work.

This exists so that at least one test exercises a map that was not synthesized by
the test suite itself.

Whether OpenEye reads MRC is **not assumed** -- `OEGridFileType` enumerates CCP4
but not MRC. Determining this is deferred to Phase 2, where map I/O becomes
public surface. Phase 1 uses CCP4 only.

Note that `tests/python/conftest.py:11-15` currently inserts `benchmarks/` onto
`sys.path` to borrow MRC and CCP4 readers. Replacing that with `OEReadGrid` is a
Phase 2 concern; Phase 1 does not touch it.

## 4. Safety Fixes

Sections 4.1 through 4.3 are undefined behavior, crashes, memory errors, and the
input validation that makes them unreachable. Section 4.4 is wrapper hygiene --
correctness-adjacent but not memory-unsafe -- and is labeled separately rather
than folded under a "safety" claim it does not meet.

Every item is paired with the Tier 2 pins to demonstrate numeric neutrality.

### 4.1 Binding layer (`swig/maptitude.i`)

Three defects sharing one root cause: the cross-SWIG-runtime bridge trusts
unvalidated input. maptitude is generated against SWIG runtime v5 while OpenEye
ships v4, so wrapped OE objects cannot be unwrapped through the normal SWIG
mechanism. The existing workaround is struct punning through
`_SwigPyObjectCompat` (`:100-103`) combined with `PyObject_IsInstance` type
checkers (`:121-180`).

#### 4.1.1 Mask typemap

`:389-391` reads:

```c
$1 = ($input == Py_None) ? 1 : 1;  // Accept any object; runtime check in %typemap(in)
```

The typecheck accepts every object unconditionally, and the comment's promised
runtime check does not exist in the `%typemap(in)` at `:373-387`. Input flows to
`_maptitude_extract_swig_ptr` (`:105-114`), which reinterpret-casts the object
and reads a pointer at `PyObject_HEAD + 8`. `maptitude.rscc(mol, grid, mask="x")`
dereferences an arbitrary pointer.

Fix: add one checker following the macro at `:121`,

```c
DEFINE_OE_TYPE_CHECKER(oeunaryatompred, "openeye.oechem", "OEUnaryAtomPred")
```

and gate both the `%typemap(typecheck)` at `:389-391` and the `%typemap(in)` at
`:373-387` on it.

The mask is a nullable pointer, not a reference, so it does not use the existing
`OE_CROSS_RUNTIME_REF_TYPEMAPS` macro unchanged: the typecheck must accept
`Py_None` and the `in` typemap must map `None` to `nullptr`. Everything else --
the checker call, the extractor, the failure path -- follows the established
pattern.

`OEUnaryAtomPred` is the verified Python base of
`OESystem::OEUnaryPredicate<OEChem::OEAtomBase>`. The full MRO is
`OEIsHeavy -> OEUnaryAtomPred -> OEUnaryAtomBoolFunc -> object`. `OEIsHeavy`,
`OEAndAtom`, `OENotAtom`, `OEHasResidueNumber`, and `OEIsBackboneAtom` were each
confirmed to satisfy `isinstance(o, oechem.OEUnaryAtomPred)`, so simple,
composed, and negated predicates all continue to work.

#### 4.1.2 Extractor guard

`_maptitude_extract_swig_ptr` gains a guard that rejects non-SWIG objects and
returns `NULL` rather than garbage.

**This is depth, not a fix.** Struct punning across two SWIG runtimes cannot be
made safe, only unreachable from bad input. The typemap checker in 4.1.1 is the
actual defense. This is stated explicitly in the spec and should be stated in a
code comment, because a future reader will otherwise assume the extractor is
hardened and relax a typemap on that belief.

#### 4.1.3 Cross-allocator double free

`_maptitude_wrap_as_oe_grid` (`:185-218`) constructs an `OEScalarGrid` through
OpenEye's runtime via `PyObject_CallNoArgs(grid_cls)` at `:200`, then at
`:214-215`:

```c
_SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
delete reinterpret_cast<OESystem::OEScalarGrid*>(swig_this->ptr);
swig_this->ptr = grid;
```

maptitude's `delete` frees an allocation made by OpenEye's allocator, and
OpenEye subsequently frees an allocation made by maptitude's. On a static build
with differing allocator state this is a genuine heap corruption path.

Fix: replace the pointer swap with a value copy into the OE-constructed object.
Numerically identical; costs one grid memcpy. Phase 5 may revisit with an
out-parameter API that eliminates the copy.

### 4.2 FFTW lifetime (`src/DensityCalculator.cpp`)

Nine `fftw_alloc_complex` calls (`:379, 400, 401, 437, 457, 458, 470, 471, 572`)
have no null check. Plans and buffers leak on any throw between allocation and
cleanup.

Fix: `std::unique_ptr` with `fftw_free` and `fftw_destroy_plan` deleters, and
null checks that throw `GridError`.

Add a planner mutex. To be precise about why: **there is no race today.** The
OpenMP region at `:348` contains no plan calls, and all five plan sites
(`:407, 438, 463, 489, 573`) are single-threaded. Only plan creation and
destruction need the mutex; `fftw_execute` is documented as thread-safe and must
stay outside it. The exposure is a caller invoking `fc_density` from two Python
threads, which the GIL does not prevent because SWIG releases it. FFTW's planner
is not thread-safe. The mutex costs nothing on the current path.

### 4.3 Input validation

| Site | Change |
|---|---|
| `combine_maps`, `diff_to_calc` (`src/GridOps.cpp:24-32`) | `OEGridSameGeometry` replaces the origin-blind dimension and spacing check |
| `DensityCalculator` | Accept only orthorhombic cells, instead of silently computing a wrong `s2` at `:73-75, :420-422, :515-517, :549-551` (predicate below) |
| `UnitCell` | Require positive lengths and a realizable angle triple (below) |
| `SymOp` | `std::isdigit(static_cast<unsigned char>(ch))`; restrict rotation coefficients to {-1, 0, 1} |
| `QScoreOptions` | Reject degenerate sampling parameters (below) |
| `wrap_and_pad_grid` | Throw `StructureError` on an empty atom set; reserve `nullptr` for "no padding needed" |

Three points that warrant explicit statement rather than burial in the table:

**`OEGridSameGeometry` strictness.** The template
(`oesystem/grid_util.h:112`) compares dimensions, midpoints, and spacing with
exact float equality. Today's check at `src/GridOps.cpp:29` uses a 1e-6 spacing
tolerance and never compares origin at all. Adopting OE's version is therefore
stricter in two ways. The intended pipeline is unaffected: `fc_density` builds
its output by copy-constructing from the observed grid
(`src/DensityCalculator.cpp:590`), so geometry is bit-identical. Two maps loaded
from separate files whose spacings differ in the final float bit would now raise
where they previously combined. This is judged correct behavior -- element `i` of
two grids must denote the same physical point for a combination to mean anything,
which is precisely what the missing origin check failed to guarantee.

**Symmetry operator coefficients.** Restricting rotation coefficients to
{-1, 0, 1} also closes a round-trip defect: `SymOp::ToString` currently emits
malformed output for a coefficient such as `2`, which the parser accepts. Making
the parser reject what the serializer cannot represent removes the asymmetry.

**Cell validity: three independent checks, in order.** These do not collapse
into one criterion, and the order matters because each assumes the previous
passed.

1. **Lengths.** `a`, `b`, `c` finite and strictly positive.
2. **Angle range.** Each of `alpha`, `beta`, `gamma` finite and strictly within
   (0, 180) degrees.
3. **Realizability.** The volume radicand is strictly positive:

   ```
   1 - cos^2(alpha) - cos^2(beta) - cos^2(gamma)
     + 2 cos(alpha) cos(beta) cos(gamma)  >  0
   ```

Check 3 does **not** subsume check 2. Cosine is not injective over the reals:
`cos(200 deg) == cos(160 deg)`, so a nonsensical 200-degree angle produces the
same radicand as a legitimate 160-degree one and passes silently. Conversely
check 2 does not subsume check 3 -- the triple (20, 20, 150) has every angle in
range and still describes no lattice. Both are required.

**Orthorhombic predicate for `DensityCalculator`.** State this as an acceptance
condition, not a rejection condition, because the negation is easy to invert by
accident:

> Accept only if `fabs(cos(alpha)) < 1e-9` **and** `fabs(cos(beta)) < 1e-9`
> **and** `fabs(cos(gamma)) < 1e-9`. Throw `CellError` if any of the three is
> `>= 1e-9`.

A 90-degree angle gives `cos == 0`, so all three near-zero cosines is the
*orthorhombic* case -- the one Phase 1 continues to support. The check runs after
the three cell-validity checks above, so it never sees a malformed cell. This is
the valid-domain narrowing recorded in Section 1.2.

**`QScoreOptions` validation.** The type has no shell-count field. Its actual
members (`include/maptitude/QScoreOptions.h:53-58`) are `sigma_`, `d_rad_`,
`to_rad_`, `num_points_`, `normalize_map_`, and `isolate_points_`. Require:

| Field | Accessor | Condition | Consequence today |
|---|---|---|---|
| `sigma_` | `GetSigma` | `> 0` | Degenerate Gaussian |
| `d_rad_` | `GetRadialStep` | `> 0` | **Non-terminating loop** -- the radial loop advances by this value |
| `to_rad_` | `GetMaxRadius` | `> 0` | No shells sampled |
| `num_points_` | `GetNumPoints` | `>= 1` | No points per shell; `unsigned`, so only zero is reachable |

The radial-step case is the serious one: a non-positive step hangs the process
rather than returning a wrong answer. Each rejection gets its own test.

**`CellError`.** Unit cell validation fits neither `StructureError` nor
`GridError`. Add `CellError` to `include/maptitude/Error.h` following the
existing pattern, with a corresponding arm in the SWIG `%exception` block.

The `wrap_and_pad_grid` change is the only return-contract change in Phase 1 and
is recorded in Section 1.2.

### 4.4 Python wrapper hygiene

**Caller mutation.** The `rscc` wrapper at `swig/maptitude.i:906` and `rsr` at
`:934` mutate the `options` object passed by the caller. Copy before mutating.

**Coverage sigma sentinel.** The `coverage` wrapper uses `if sigma != 1.0` as a
proxy for "was this argument supplied?". Change the default to `sigma=None` and
test for `None`.

This is an **explicit exception to the neutrality invariant** and is recorded in
Section 1.2. `CoverageOptions` defaults to `sigma_ = 1.0`, so the sentinel is
harmless in the common case. A caller who passes `sigma=1.0` explicitly alongside
an `options` object carrying a different sigma currently receives the options'
value and will afterwards receive 1.0. The combination is rare and unambiguously
a caller bug, but the change is numeric, and no reasonable pin will catch it.

**Radius map asymmetry -- deferred, not fixed.** `_radius_map` in the `rscc`
wrapper (`:900-904`) omits `"adaptive"`; the `rsr` equivalent (`:927-932`)
includes it, so `radius="adaptive"` raises `KeyError` for RSCC only. The audit
recorded this as a typo. It is not one.

`src/Metric.cpp` has two radius switches. The RSR path at `:241-251` handles all
four enumerators including `AtomRadius::ADAPTIVE` at `:251`. The RSCC path at
`:140-147` handles only `FIXED`, `SCALED`, and `BINNED` -- there is no `ADAPTIVE`
case. Adding the wrapper entry would not enable adaptive radii for RSCC; it would
route the request into the fallthrough and return a `BINNED` number under an
`adaptive` label.

So the missing map entry is a *symptom* of an unimplemented C++ branch, and
fixing it in Phase 1 would either ship a knowingly wrong number or require
implementing `ADAPTIVE` in the RSCC switch -- a correctness change this phase
defers. **Leave both the wrapper and the switch alone.** A `KeyError` is a
better outcome than a mislabeled score. This moves to the phase that fixes the
correctness bugs, where the switch and the map are fixed together.

Phase 1's only obligation here is to stop calling it a typo: record the real
cause in the audit follow-up so the next phase does not "fix" the wrapper in
isolation.

**Duplicated helper.** `_has_openeye` is defined twice in
`tests/python/test_maptitude.py`, at `:11-17` and `:205-211`. Remove the second.

## 5. Error Contract

### 5.1 The problem

`include/maptitude/Error.h` defines three exception types. The SWIG `%exception`
block at `swig/maptitude.i:406-419` maps all three to `SWIG_ValueError`:

```c
} catch (const Maptitude::StructureError& e) {
    SWIG_exception(SWIG_ValueError, e.what());
} catch (const Maptitude::GridError& e) {
    SWIG_exception(SWIG_ValueError, e.what());
} catch (const Maptitude::SymOpError& e) {
    SWIG_exception(SWIG_ValueError, e.what());
}
```

From Python the three are indistinguishable from each other and from a
`ValueError` raised anywhere else in the call stack. Phase 1 roughly triples the
number of ways the library raises.

### 5.2 The taxonomy

```
MaptitudeError(Exception)
|-- StructureError
|-- GridError
|-- SymOpError
+-- CellError
```

Implementation. The export chain has three links, and skipping the middle one is
the easy mistake: `%init` binds attributes on the **extension** module
`_maptitude`, but `python/maptitude/__init__.py` imports from the **proxy**
module `.maptitude`, and the SWIG proxy does not mirror arbitrary extension
attributes into its own namespace. Classes created in `%init` alone are
unreachable at the documented import path.

1. **Declare** file-static `PyObject*` globals in the `%{ %}` header block, one
   per exception type, so the `%exception` arms have something to reference.
2. **Create and bind** the five classes in `%init` with
   `PyErr_NewException("maptitude.GridError", <base>, NULL)`, assign each to its
   static global, and `PyModule_AddObject` them onto `_maptitude`.
   `MaptitudeError` is created first with base `NULL` (deriving from
   `Exception`); the other four pass it as their base.
3. **Alias into the proxy** with a `%pythoncode` block:

   ```python
   MaptitudeError = _maptitude.MaptitudeError
   StructureError = _maptitude.StructureError
   GridError      = _maptitude.GridError
   SymOpError     = _maptitude.SymOpError
   CellError      = _maptitude.CellError
   ```

   This is the link that makes the names visible in `python/maptitude/maptitude.py`.
4. **Rewrite the `%exception` arms** from
   `SWIG_exception(SWIG_ValueError, e.what())` to
   `PyErr_SetString(<static global>, e.what()); SWIG_fail;`, adding the
   `CellError` arm. The generic `std::exception` and `catch (...)` arms stay as
   they are -- an unexpected C++ exception is not a maptitude error and should
   keep surfacing as `RuntimeError`.
5. **Re-export** all five names from the explicit list at
   `python/maptitude/__init__.py:568`, so callers write
   `except maptitude.GridError`.

A test that imports `maptitude` and asserts each of the five names is present and
is a subclass of `MaptitudeError` (and that `MaptitudeError` subclasses
`Exception`) is the cheapest guard against any link in this chain silently
breaking during a SWIG regeneration.

The C++ side changes only by the addition of `CellError`.

`MaptitudeError` derives from `Exception`, not `ValueError`. Deriving from
`ValueError` would preserve existing `except ValueError` call sites for free, but
the free-rein budget makes that compatibility unnecessary, and the clean base is
the better long-term contract.

**This is a deliberate scope addition.** It is new public API rather than a
safety repair -- the only such addition in Phase 1. It is included because
defining the contract at the moment the number of raises triples is materially
cheaper than retrofitting it in Phase 2 onto a larger surface.

### 5.3 Message content

Every raise, new and existing, includes the offending values inline: the
mismatched dimensions, the two spacings, the angle that was not 90 degrees, the
character that failed to parse, the symmetry operator string. The current
`"Grid dimensions must match for combination"` does not say what they were.

## 6. Sequencing

Steps 2 and 4 are what make the neutrality claim mechanical rather than asserted.
Their order is load-bearing.

1. **Fix the build.** Delete the stale `build/CMakeCache.txt`, correct
   `CMakePresets.json`, reconfigure against OpenEye 2026.1.0, and confirm the
   existing eight C++ test files and the Python suite pass. If any existing test
   drifts at this step, isolate and understand the cause before proceeding -- a
   shift originating in OpenEye must not be baked into the pins.
2. **Generate and commit characterization pins** against the unmodified library.
3. **Apply Sections 4 and 5.**
4. **Confirm the pins still pass**, with only the exceptions in Section 1.2 and
   any pin whose input is now correctly rejected.
5. **CI and build config:** add the Linux C++ test job; raise *every* OpenEye
   selector in Section 2.3 together with the `pyproject.toml` floor; add the
   version-assertion step; extend `vrzn.toml`.
6. **Documentation:** update `README.md` for the exception taxonomy and the
   narrowed cell-support domain; create `CHANGELOG.md`, recording the
   non-orthorhombic rejection as a capability regression; `vrzn bump minor -y`.

Pins written after the fixes prove nothing. Step 2 must precede step 3.

## 7. Exit Criteria

Phase 1 is complete when all of the following hold:

- The library configures and compiles clean from a fresh checkout against
  OpenEye 2026.1.0, using the committed preset and no manual cache surgery.
- `ctest` runs in CI on Linux and passes.
- CI asserts that both the C++ SDK and the `openeye-toolkits` package resolve to
  2026.1, and a built wheel's `_build_info.OPENEYE_BUILD_VERSION` agrees.
- The characterization pins pass, with only the Section 1.2 exceptions.
- Tier 1 analytic fixtures exist, one per metric, asserting the specific
  properties tabulated in Section 3.1.
- No reachable path in the binding layer reads an unvalidated pointer.
- `fc_density` leaks nothing and null-checks every allocation.
- All five exception classes are importable from `maptitude` and correctly
  parented, verified by test.
- `README.md` and `CHANGELOG.md` reflect the changes; the version is 0.3.0 and
  every managed location agrees.

Not exit criteria: any correctness bug fixed, any performance improvement, any
new metric, non-orthogonal cell support, or the consolidation refactor.

## 8. Risks

**Pin coverage is not proof.** 1,363 untested lines means some paths will have no
pin, and a safety fix could move a number in one of them unnoticed. Mitigation is
coverage-guided pin selection -- generate a coverage report during step 2 and
target the gaps -- not exhaustiveness. The pins raise confidence substantially;
they do not establish neutrality as a theorem.

**Simultaneous OpenEye bump.** The 2026.1.0 upgrade lands alongside every other
change, so a numeric shift originating inside OpenEye would present as a
maptitude regression. Step 1 of the sequence exists to isolate this: the
pre-existing suite must be seen to pass on the new toolkit before any pin is
generated.

**Unrelated working-tree changes.** Six files are currently modified and
uncommitted: `.gitignore`, `CMakeLists.txt`, `benchmarks/helpers.py`,
`pyproject.toml`, `tests/python/conftest.py`, and `tests/python/test_validation.py`.
Phase 1 touches `CMakeLists.txt` and `pyproject.toml` among these. Those edits
must be preserved, not overwritten.

## Appendix: OpenEye Capability Inventory

Confirmed present in both the C++ and Python APIs of OpenEye 2026.1.0. This
inventory drove the OE-contraction approach and determines the phase assignment
of each substitution.

| OpenEye capability | maptitude today | Phase |
|---|---|---|
| `OEGridSameGeometry` (`oesystem/grid_util.h:61`) | Origin-blind check at `src/GridOps.cpp:24-32` | 1 |
| `OEReadGrid` / `OEWriteGrid` (CCP4, XPLOR, GRD, Grasp, Ascii) | No map I/O at all | 1 (fixtures), 2 (public API) |
| `OEAddScalarGrid`, `OEMultiplyScalarGrid`, `OEDivideScalarGrid`, `OESubtractGrid` | `combine_maps` reimplements | 2 |
| `OEMakeRegularSubGrid`, `OEMakeGridFromCenterAndExtents` | `wrap_and_pad_grid` | 3 |
| `OEQuadraticInterpolationAndDerivatives` | Trilinear only | 3 |
| `OESigmaNormalizeGrid` | Hand-rolled Q-score normalization | 3 |
| `OEMaskGridByCoordsAndRadii`, `OEMaskGridByMolecule` | Hand-rolled point selection | 3 |
| `OESkewGrid`; `OEReadMTZ`, `OEReadCIFGridFile` | Orthorhombic only; cannot consume either format | 4 |

Substitutions are split by whether they change numeric output. Phase 1 takes only
`OEGridSameGeometry`, which produces new errors but no new numbers, and
`OEReadGrid` for test fixtures, which is additive. Phase 2 takes the arithmetic
operators, neutral modulo float-versus-double accumulation. Phase 3 takes the
four that are *not* neutral -- `OEMakeRegularSubGrid` rounds dimensions as
`1 + (unsigned)((extent + 1e-5) / spacing)`, the quadratic interpolant differs
from trilinear, sigma normalization differs from the hand-rolled version, and
`OEMaskGridByCoordsAndRadii` applies Gaussian rather than binary mask semantics.

The sharpest consequence of the inventory: `OEReadMTZ` returns an `OESkewGrid`,
so maptitude cannot currently score a map loaded from an MTZ file -- the most
natural crystallographic input. Phase 4 addresses this.

In-house Fc generation is retained. It was considered for removal, but
`fc_density` appears in the README quick start at line 43 and is the documented
means of obtaining a `calc_grid`; `rscc` without one throws at
`src/Metric.cpp:117` ("auto-generation not yet supported"). OpenEye provides no
coordinates-to-Fc path. `OEMakeMolecularGaussianGrid` is a Grant/Pickup shape
Gaussian used for ROCS overlays, with no B-factors, occupancies, unit cell, or
symmetry, and is not a Cromer-Mann structure-factor calculation.
