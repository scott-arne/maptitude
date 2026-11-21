# Maptitude: OpenEye-SWIG Template Alignment

Align maptitude to the openeye-swig cookiecutter template patterns, tools, and conventions.

## 0. Prerequisite: Fix Version Drift

Version numbers are out of sync. `maptitude.h` and `swig/maptitude.i` are at `0.1.0` while
`pyproject.toml`, `CMakeLists.txt`, and `__init__.py` are at `0.1.2`. Fix all locations to
`0.1.2` before adding vrzn, so vrzn starts from a consistent state.

Locations to fix:
- `include/maptitude/maptitude.h` lines 25-29: `MAPTITUDE_VERSION_MAJOR/MINOR/PATCH`
- `swig/maptitude.i` line 1027: `__version__ = "0.1.0"` in `%pythoncode` block

## 1. SWIG Typemaps: Hand-Written to Macro-Based

Replace ~200 lines of individually hand-written typemaps with the template's macro system.

**Replace manual type-checkers with macro:**
```c
// Before: 3 individual functions (_maptitude_is_oemolbase, etc.)
// After: DEFINE_OE_TYPE_CHECKER macro instantiations
DEFINE_OE_TYPE_CHECKER(oemolbase,    "openeye.oechem", "OEMolBase")
DEFINE_OE_TYPE_CHECKER(oeatombase,   "openeye.oechem", "OEAtomBase")
DEFINE_OE_TYPE_CHECKER(oescalargrid, "openeye.oegrid", "OEScalarGrid")
#undef DEFINE_OE_TYPE_CHECKER
```

**Replace hand-written typemap blocks with macro calls:**
```swig
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolBase, _maptitude_is_oemolbase, "Expected OEMolBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEAtomBase, _maptitude_is_oeatombase, "Expected OEAtomBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEScalarGrid, _maptitude_is_oescalargrid, "Expected OEScalarGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OEScalarGrid, _maptitude_is_oescalargrid, "Expected OEScalarGrid or None.")
```

**Expand forward declarations** to match the template's broader set (OEBio, OEDocking, OEPlatform types).

**Add version defines** to the SWIG file (tracked by vrzn):
```swig
#define MAPTITUDE_VERSION_MAJOR 0
#define MAPTITUDE_VERSION_MINOR 1
#define MAPTITUDE_VERSION_PATCH 2
```

**Preserved as-is:**
- `OEUnaryPredicate<OEAtomBase>*` typemap (maptitude-specific, not in template)
- `OEScalarGrid*` return typemap + `_maptitude_wrap_as_oe_grid` helper
- Exception handling (StructureError, GridError, SymOpError) — more specific than template's generic handler
- All API declarations, template instantiations, `%pythoncode` blocks
- STL typemap includes (`std_vector.i`, `std_map.i`, `std_array.i`) — needed for maptitude's container types
- `__version__` in `%pythoncode` block (dual source with `__init__.py`; both tracked by vrzn)

## 2. Build Script: Custom to TOML-Driven

Replace `scripts/build_python.py` (571 lines, maptitude-specific) with the template's generic
TOML-driven version (707 lines). The template version reads all project-specific config from
`[tool.oe-build]` in pyproject.toml.

Add `[tool.oe-build]` to `pyproject.toml`:
```toml
[tool.oe-build]
package-name = "maptitude"
cmake-test-flag = "MAPTITUDE_BUILD_TESTS"
rpath-strategy = "platform"
expected-missing-libs = [
    "liboechem", "liboesystem", "liboeplatform",
    "liboemath", "libzstd", "liboegrid", "liboefizzchem",
    "liboegraphsim", "liboeshape", "liboeff",
    "liboespicoli", "liboezap", "liboequacpac",
    "liboedepict", "liboegrapheme", "liboemolprop",
    "liboeiupac", "liboefastrocs",
]

[tool.oe-build.extra-cmake-defines]
```

The full set of expected-missing-libs is preserved from the current build script to avoid
reintroducing delocate warnings for transitive OpenEye dependencies.

## 3. Version Management: scripts/version.py to vrzn

Remove `scripts/version.py` (custom, depends on rich_click). Add `vrzn.toml` tracking 7
version locations with `prefix = "MAPTITUDE"` for C/SWIG define entries:
- `pyproject.toml` (root, semver in `[project].version`)
- `python/pyproject.toml` (semver in `[project].version`)
- `python/maptitude/__init__.py` (`__version__` string)
- `python/maptitude/__init__.py` (`__version_info__` tuple)
- `CMakeLists.txt` (project VERSION)
- `include/maptitude/maptitude.h` (C defines, prefix=MAPTITUDE)
- `swig/maptitude.i` (SWIG defines, prefix=MAPTITUDE)

Add `vrzn>=0.1.0` to `[project.optional-dependencies].dev`.

## 4. Python __init__.py Updates

**Add `_preload_bundled_libs()`** from template: handles auditwheel-bundled `.libs` directory
on Linux with multi-pass loading for inter-library dependencies.

**Update `_preload_shared_libs()`** to also cover macOS (template runs on both Linux and
macOS). Current version is Linux-only. Template version uses platform-aware file extension
filtering (`.dylib` on macOS, `.so` on Linux).

**Update `_ensure_library_compat()` regex** to add `$` anchor matching the template pattern.

Initialization sequence becomes:
```python
_ensure_library_compat()
_preload_shared_libs()     # UPDATED: now also covers macOS
_preload_bundled_libs()    # NEW
_check_openeye_version()
```

## 5. CMakeLists.txt Changes

- Bump `cmake_openeye` from `v1.0.0` to `v1.0.2`
- Add `option(MAPTITUDE_USE_STABLE_ABI "Use Python stable ABI" ON)` — this is a bugfix:
  the variable is already referenced in `swig/CMakeLists.txt` but was never declared,
  silently evaluating to empty for local builds
- Change `option(MAPTITUDE_UNIVERSAL2 ...)` default from `OFF` to `ON`
- Delete `cmake/FindOpenEye.cmake` (already deleted in working tree)
- Retain `cmake/FindFFTW3.cmake` and the `CMAKE_MODULE_PATH` append (maptitude-specific)

## 6. Test Structure

- Split `tests/CMakeLists.txt` into delegator + `tests/cpp/CMakeLists.txt`
- Move GoogleTest FetchContent + test executable into `tests/cpp/CMakeLists.txt`
- Bump GoogleTest v1.14.0 to v1.15.2, add `GIT_SHALLOW TRUE`
- Switch from `GTest::gtest` to `GTest::gtest_main`; remove `tests/cpp/test_main.cpp`
  (verified: contains only default gtest main boilerplate)
- Add `tests/python/conftest.py` with OpenEye import guard and molecule fixtures

## 7. CMakePresets.json

Restructure to use hidden "default" base preset with debug/release inheriting from it
(template pattern). Retain `Python3_EXECUTABLE` in the default preset so local builds
continue to find the correct Python.

## 8. CI/CD Workflow (Low Priority)

- Migrate hardcoded values to GitHub Variables (`OPENEYE_VERSION`, SDK filenames)
- Lean on template's build_python.py for delocate/RPATH instead of inlining

## Out of Scope

- C++ source and header files (unchanged beyond version macros in maptitude.h)
- Project-specific SWIG API declarations and %pythoncode blocks
- python/pyproject.toml (unchanged)
- License, README
