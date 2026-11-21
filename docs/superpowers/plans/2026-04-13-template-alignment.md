# OpenEye-SWIG Template Alignment Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Align the maptitude project to the openeye-swig cookiecutter template patterns, tools, and conventions.

**Architecture:** Migrate SWIG typemaps to template's macro-based system, replace custom build and version scripts with template-standard tools (TOML-driven build_python.py, vrzn), and align __init__.py, CMake, and test structure to template patterns.

**Tech Stack:** CMake 3.16+, SWIG 4+, scikit-build-core, Python 3.10+, vrzn, GoogleTest 1.15.2

**Spec:** `docs/superpowers/specs/2026-04-13-template-alignment-design.md`

**Template reference:** `/Users/johnss51/Development/cookiecutter/openeye-swig`

---

### Task 1: Fix Version Drift

Version numbers are out of sync: `maptitude.h` and `maptitude.i` are at `0.1.0` while `pyproject.toml`, `CMakeLists.txt`, and `__init__.py` are at `0.1.2`.

**Files:**
- Modify: `include/maptitude/maptitude.h:25-29`
- Modify: `swig/maptitude.i:409-411` (version macros)
- Modify: `swig/maptitude.i:1027` (`__version__` in `%pythoncode`)

- [ ] **Step 1: Fix version macros in maptitude.h**

In `include/maptitude/maptitude.h`, change lines 25-29:

```c
/** @brief Major version number */
#define MAPTITUDE_VERSION_MAJOR 0
/** @brief Minor version number */
#define MAPTITUDE_VERSION_MINOR 1
/** @brief Patch version number */
#define MAPTITUDE_VERSION_PATCH 2
```

- [ ] **Step 2: Fix version macros in maptitude.i**

In `swig/maptitude.i`, change lines 409-411:

```swig
#define MAPTITUDE_VERSION_MAJOR 0
#define MAPTITUDE_VERSION_MINOR 1
#define MAPTITUDE_VERSION_PATCH 2
```

- [ ] **Step 3: Fix __version__ in maptitude.i %pythoncode**

In `swig/maptitude.i`, change line 1027:

```python
__version__ = "0.1.2"
```

- [ ] **Step 4: Verify all versions match**

Run:
```bash
grep -n 'VERSION_MAJOR\|VERSION_MINOR\|VERSION_PATCH' include/maptitude/maptitude.h swig/maptitude.i
grep -n '__version__' python/maptitude/__init__.py swig/maptitude.i
grep -n 'version' pyproject.toml python/pyproject.toml CMakeLists.txt | grep -i '[0-9]\.[0-9]'
```
Expected: All show `0.1.2` consistently.

---

### Task 2: Refactor SWIG Typemaps to Macro-Based System

Replace ~200 lines of hand-written typemaps with the template's macro system. The existing typemaps work identically — this is a structural refactor for maintainability.

**Files:**
- Modify: `swig/maptitude.i:30-365` (forward declarations + type checkers + typemaps)

**Reference:** Template SWIG file at `/Users/johnss51/Development/cookiecutter/openeye-swig/{{cookiecutter.project_slug}}/swig/{{cookiecutter.project_slug}}.i`

- [ ] **Step 1: Replace forward declarations (lines 30-44)**

Replace the current minimal forward declarations with the template's broader set. Change lines 30-44 to:

```swig
// ============================================================================
// Forward declarations for cross-module SWIG type resolution
// ============================================================================
// These enable typemaps for OpenEye types whose definitions live in the
// OpenEye SWIG runtime (v4). Only types you actually use in your wrapped API
// need full #include — forward declarations suffice for the typemaps.

namespace OEChem {
    class OEMolBase;
    class OEMCMolBase;
    class OEMol;
    class OEGraphMol;
    class OEAtomBase;
    class OEBondBase;
    class OEConfBase;
    class OEMatchBase;
    class OEMolDatabase;
    class oemolistream;
    class oemolostream;
    class OEQMol;
    class OEResidue;
    class OEUniMolecularRxn;
}

namespace OEBio {
    class OEDesignUnit;
    class OEHierView;
    class OEHierResidue;
    class OEHierFragment;
    class OEHierChain;
    class OEInteractionHint;
    class OEInteractionHintContainer;
}

namespace OEDocking {
    class OEReceptor;
}

namespace OEPlatform {
    class oeifstream;
    class oeofstream;
    class oeisstream;
    class oeosstream;
}

namespace OESystem {
    class OEScalarGrid;
    class OERecord;
    class OEMolRecord;
}

namespace OESystem {
    template <class T> class OEUnaryPredicate;
}
```

Note: The `OEUnaryPredicate` template declaration is maptitude-specific and must be kept.

- [ ] **Step 2: Replace type checkers with DEFINE_OE_TYPE_CHECKER macro (lines 59-164)**

Replace the entire `%{ ... %}` block (lines 59-164) with the template's macro-based approach. The `_SwigPyObjectCompat` struct, `_maptitude_extract_swig_ptr`, and `_maptitude_wrap_as_oe_grid` remain the same — only the type checker functions change to use the macro.

Replace lines 59-164 with:

```swig
%{
// Minimal SwigPyObject layout compatible across SWIG runtime versions.
// The actual struct may have more fields, but ptr is always first after
// PyObject_HEAD.
struct _SwigPyObjectCompat {
    PyObject_HEAD
    void *ptr;
};

static void* _maptitude_extract_swig_ptr(PyObject* obj) {
    PyObject* thisAttr = PyObject_GetAttrString(obj, "this");
    if (!thisAttr) {
        PyErr_Clear();
        return NULL;
    }
    void* ptr = ((_SwigPyObjectCompat*)thisAttr)->ptr;
    Py_DECREF(thisAttr);
    return ptr;
}

// ---- Type checker generator macro ----
// Generates a cached isinstance checker for an OpenEye Python type.
// TAG:    identifier suffix (e.g., oemolbase)
// MODULE: Python module string (e.g., "openeye.oechem")
// CLASS:  Python class name string (e.g., "OEMolBase")
#define DEFINE_OE_TYPE_CHECKER(TAG, MODULE, CLASS) \
    static PyObject* _maptitude_oe_##TAG##_type = NULL; \
    static bool _maptitude_is_##TAG(PyObject* obj) { \
        if (!_maptitude_oe_##TAG##_type) { \
            PyObject* mod = PyImport_ImportModule(MODULE); \
            if (mod) { \
                _maptitude_oe_##TAG##_type = PyObject_GetAttrString(mod, CLASS); \
                Py_DECREF(mod); \
            } \
            if (!_maptitude_oe_##TAG##_type) return false; \
        } \
        return PyObject_IsInstance(obj, _maptitude_oe_##TAG##_type) == 1; \
    }

// ---- Molecule types (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oemolbase,    "openeye.oechem", "OEMolBase")
DEFINE_OE_TYPE_CHECKER(oemcmolbase,  "openeye.oechem", "OEMCMolBase")
DEFINE_OE_TYPE_CHECKER(oemol,        "openeye.oechem", "OEMol")
DEFINE_OE_TYPE_CHECKER(oegraphmol,   "openeye.oechem", "OEGraphMol")
DEFINE_OE_TYPE_CHECKER(oeqmol,       "openeye.oechem", "OEQMol")

// ---- Atom / bond / conformer / residue (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeatombase,   "openeye.oechem", "OEAtomBase")
DEFINE_OE_TYPE_CHECKER(oebondbase,   "openeye.oechem", "OEBondBase")
DEFINE_OE_TYPE_CHECKER(oeconfbase,   "openeye.oechem", "OEConfBase")
DEFINE_OE_TYPE_CHECKER(oeresidue,    "openeye.oechem", "OEResidue")
DEFINE_OE_TYPE_CHECKER(oematchbase,  "openeye.oechem", "OEMatchBase")

// ---- Molecule I/O (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oemolistream, "openeye.oechem", "oemolistream")
DEFINE_OE_TYPE_CHECKER(oemolostream, "openeye.oechem", "oemolostream")
DEFINE_OE_TYPE_CHECKER(oemoldatabase,"openeye.oechem", "OEMolDatabase")

// ---- Reactions (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeunimolecularrxn, "openeye.oechem", "OEUniMolecularRxn")

// ---- Platform streams (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeifstream,   "openeye.oechem", "oeifstream")
DEFINE_OE_TYPE_CHECKER(oeofstream,   "openeye.oechem", "oeofstream")
DEFINE_OE_TYPE_CHECKER(oeisstream,   "openeye.oechem", "oeisstream")
DEFINE_OE_TYPE_CHECKER(oeosstream,   "openeye.oechem", "oeosstream")

// ---- Records (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oerecord,     "openeye.oechem", "OERecord")
DEFINE_OE_TYPE_CHECKER(oemolrecord,  "openeye.oechem", "OEMolRecord")

// ---- Bio / hierarchy (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oedesignunit, "openeye.oechem", "OEDesignUnit")
DEFINE_OE_TYPE_CHECKER(oehierview,   "openeye.oechem", "OEHierView")
DEFINE_OE_TYPE_CHECKER(oehierresidue,"openeye.oechem", "OEHierResidue")
DEFINE_OE_TYPE_CHECKER(oehierfragment,"openeye.oechem","OEHierFragment")
DEFINE_OE_TYPE_CHECKER(oehierchain,  "openeye.oechem", "OEHierChain")
DEFINE_OE_TYPE_CHECKER(oeinteractionhint,          "openeye.oechem", "OEInteractionHint")
DEFINE_OE_TYPE_CHECKER(oeinteractionhintcontainer, "openeye.oechem", "OEInteractionHintContainer")

// ---- Grid (openeye.oegrid) ----
DEFINE_OE_TYPE_CHECKER(oescalargrid, "openeye.oegrid", "OEScalarGrid")

// ---- Docking (openeye.oedocking) ----
DEFINE_OE_TYPE_CHECKER(oereceptor,   "openeye.oedocking", "OEReceptor")

#undef DEFINE_OE_TYPE_CHECKER

// ---- OEScalarGrid return-type helper (zero-copy pointer swap) ----
static PyObject* _maptitude_wrap_as_oe_grid(OESystem::OEScalarGrid* grid) {
    if (!grid) {
        Py_RETURN_NONE;
    }
    PyObject* oegrid_mod = PyImport_ImportModule("openeye.oegrid");
    if (!oegrid_mod) {
        delete grid;
        return NULL;
    }
    PyObject* grid_cls = PyObject_GetAttrString(oegrid_mod, "OEScalarGrid");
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
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    delete reinterpret_cast<OESystem::OEScalarGrid*>(swig_this->ptr);
    swig_this->ptr = grid;
    Py_DECREF(thisAttr);
    return oe_grid;
}
%}
```

- [ ] **Step 3: Replace hand-written typemaps with macro calls (lines 166-365)**

Replace lines 166-365 (all the individual typemap blocks) with the template's macro definitions and instantiations. Keep the maptitude-specific `OEUnaryPredicate` typemap.

Replace with:

```swig
// ============================================================================
// Typemap generator macros
// ============================================================================

// Generate const-ref and non-const-ref typemaps for a cross-runtime OpenEye type.
// CPP_TYPE: fully qualified C++ type (e.g., OEChem::OEMolBase)
// CHECKER:  isinstance checker function name
// ERR_MSG:  error message on type mismatch
%define OE_CROSS_RUNTIME_REF_TYPEMAPS(CPP_TYPE, CHECKER, ERR_MSG)

%typemap(in) const CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (CHECKER($input)) {
            argp = _maptitude_extract_swig_ptr($input);
            if (argp) res = SWIG_OK;
        }
    }
    if (!SWIG_IsOK(res)) {
        SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
    }
    if (!argp) {
        SWIG_exception_fail(SWIG_NullReferenceError, "Null reference.");
    }
    $1 = reinterpret_cast< $1_ltype >(argp);
}

%typemap(typecheck, precedence=10) const CPP_TYPE& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
}

%typemap(in) CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (CHECKER($input)) {
            argp = _maptitude_extract_swig_ptr($input);
            if (argp) res = SWIG_OK;
        }
    }
    if (!SWIG_IsOK(res)) {
        SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
    }
    if (!argp) {
        SWIG_exception_fail(SWIG_NullReferenceError, "Null reference.");
    }
    $1 = reinterpret_cast< $1_ltype >(argp);
}

%typemap(typecheck, precedence=10) CPP_TYPE& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
}

%enddef

// Generate nullable-pointer typemaps (accepts None) for a cross-runtime type.
%define OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(CPP_TYPE, CHECKER, ERR_MSG)

%typemap(in) const CPP_TYPE* (void *argp = 0, int res = 0) {
    if ($input == Py_None) {
        $1 = NULL;
    } else {
        res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
        if (!SWIG_IsOK(res)) {
            if (CHECKER($input)) {
                argp = _maptitude_extract_swig_ptr($input);
                if (argp) res = SWIG_OK;
            }
        }
        if (!SWIG_IsOK(res)) {
            SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
        }
        $1 = reinterpret_cast< $1_ltype >(argp);
    }
}

%typemap(typecheck, precedence=10) const CPP_TYPE* {
    if ($input == Py_None) {
        $1 = 1;
    } else {
        void *vptr = 0;
        int res = SWIG_ConvertPtr($input, &vptr, $descriptor, 0);
        $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
    }
}

%enddef

// ============================================================================
// Typemap declarations for all OpenEye types
// ============================================================================
// Each type gets const-ref and non-const-ref typemaps. Types that commonly
// appear as optional parameters also get nullable-pointer typemaps.
// These are inert until a wrapped function signature uses the type.

// ---- Molecule hierarchy (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolBase,    _maptitude_is_oemolbase,    "Expected OEMolBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMCMolBase,  _maptitude_is_oemcmolbase,  "Expected OEMCMolBase-derived object (OEMCMolBase or OEMol).")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMol,        _maptitude_is_oemol,        "Expected OEMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEGraphMol,   _maptitude_is_oegraphmol,   "Expected OEGraphMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEQMol,       _maptitude_is_oeqmol,       "Expected OEQMol object.")

// ---- Atom / bond / conformer / residue / match (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEAtomBase,   _maptitude_is_oeatombase,   "Expected OEAtomBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEBondBase,   _maptitude_is_oebondbase,   "Expected OEBondBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEConfBase,   _maptitude_is_oeconfbase,   "Expected OEConfBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEResidue,    _maptitude_is_oeresidue,    "Expected OEResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMatchBase,  _maptitude_is_oematchbase,  "Expected OEMatchBase-derived object.")

// ---- Molecule I/O (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolistream,  _maptitude_is_oemolistream, "Expected oemolistream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolostream,  _maptitude_is_oemolostream, "Expected oemolostream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolDatabase, _maptitude_is_oemoldatabase,"Expected OEMolDatabase object.")

// ---- Reactions (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEUniMolecularRxn, _maptitude_is_oeunimolecularrxn, "Expected OEUniMolecularRxn object.")

// ---- Platform streams (OEPlatform) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeifstream, _maptitude_is_oeifstream, "Expected oeifstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeofstream, _maptitude_is_oeofstream, "Expected oeofstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeisstream, _maptitude_is_oeisstream, "Expected oeisstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeosstream, _maptitude_is_oeosstream, "Expected oeosstream object.")

// ---- Records (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OERecord,    _maptitude_is_oerecord,    "Expected OERecord object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEMolRecord, _maptitude_is_oemolrecord, "Expected OEMolRecord object.")

// ---- Bio / hierarchy (OEBio) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEDesignUnit,   _maptitude_is_oedesignunit, "Expected OEDesignUnit object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierView,     _maptitude_is_oehierview,   "Expected OEHierView object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierResidue,  _maptitude_is_oehierresidue,"Expected OEHierResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierFragment,  _maptitude_is_oehierfragment,"Expected OEHierFragment object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierChain,    _maptitude_is_oehierchain,  "Expected OEHierChain object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHint,          _maptitude_is_oeinteractionhint,          "Expected OEInteractionHint object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHintContainer, _maptitude_is_oeinteractionhintcontainer, "Expected OEInteractionHintContainer object.")

// ---- Grid (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEScalarGrid, _maptitude_is_oescalargrid, "Expected OEScalarGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OEScalarGrid, _maptitude_is_oescalargrid, "Expected OEScalarGrid or None.")

// OEScalarGrid return-type typemap (wraps C++ grid as native openeye.oegrid object)
%typemap(out) OESystem::OEScalarGrid* {
    $result = _maptitude_wrap_as_oe_grid($1);
    if (!$result) SWIG_fail;
}

// ---- Docking (OEDocking) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEDocking::OEReceptor, _maptitude_is_oereceptor, "Expected OEReceptor object.")

// ============================================================================
// Typemap: OEUnaryPredicate<OEAtomBase>* (maptitude-specific, optional atom predicate mask)
// ============================================================================
%typemap(in) const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* (void *argp = 0) {
    if ($input == Py_None) {
        $1 = NULL;
    } else {
        int res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
        if (!SWIG_IsOK(res)) {
            argp = _maptitude_extract_swig_ptr($input);
            if (!argp) {
                SWIG_exception_fail(SWIG_ArgError(SWIG_TypeError),
                    "Expected OEUnaryAtomPred or None for mask parameter.");
            }
        }
        $1 = reinterpret_cast< $1_ltype >(argp);
    }
}

%typemap(typecheck, precedence=10) const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* {
    $1 = ($input == Py_None) ? 1 : 1;  // Accept any object; runtime check in %typemap(in)
}
```

- [ ] **Step 4: Build to verify SWIG compilation**

Run:
```bash
cmake --preset debug && cmake --build build-debug --target maptitude_python
```
Expected: Compiles without errors. The generated `maptitude.py` should be identical in behavior.

---

### Task 3: CMakeLists.txt Changes

**Files:**
- Modify: `CMakeLists.txt:17-18,39`
- Delete: `cmake/FindOpenEye.cmake` (already deleted in working tree)

- [ ] **Step 1: Add MAPTITUDE_USE_STABLE_ABI option and change UNIVERSAL2 default**

In `CMakeLists.txt`, after line 17 (`option(MAPTITUDE_UNIVERSAL2 ...)`), add the stable ABI option. Also change the UNIVERSAL2 default to ON.

Change:
```cmake
option(MAPTITUDE_UNIVERSAL2 "Build universal2 binary for macOS" OFF)
```
To:
```cmake
option(MAPTITUDE_UNIVERSAL2 "Build universal2 binary for macOS" ON)
option(MAPTITUDE_USE_STABLE_ABI "Use Python stable ABI" ON)
```

- [ ] **Step 2: Bump cmake_openeye version**

In `CMakeLists.txt`, change line 39:
```cmake
    GIT_TAG v1.0.2
```

- [ ] **Step 3: Verify CMake configures**

Run:
```bash
cmake --preset debug
```
Expected: Configures successfully with MAPTITUDE_USE_STABLE_ABI=ON visible.

---

### Task 4: Replace Build Script with TOML-Driven Version

**Files:**
- Replace: `scripts/build_python.py` (copy from template, replacing cookiecutter variables)
- Modify: `pyproject.toml` (add `[tool.oe-build]` section)

**Reference:** Template build script at `/Users/johnss51/Development/cookiecutter/openeye-swig/{{cookiecutter.project_slug}}/scripts/build_python.py`

- [ ] **Step 1: Add [tool.oe-build] section to pyproject.toml**

Add the following after the existing `[tool.scikit-build.cmake.define]` section in `pyproject.toml`:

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

- [ ] **Step 2: Add vrzn to dev dependencies**

In `pyproject.toml`, change:
```toml
dev = ["pytest>=7.0"]
```
To:
```toml
dev = ["pytest>=7.0", "vrzn>=0.1.0"]
```

- [ ] **Step 3: Replace build_python.py**

Replace `scripts/build_python.py` entirely with the template version from
`/Users/johnss51/Development/cookiecutter/openeye-swig/{{cookiecutter.project_slug}}/scripts/build_python.py`.

The template version is generic — all project-specific values come from `[tool.oe-build]`.
No cookiecutter variables to substitute.

- [ ] **Step 4: Verify build script loads config**

Run:
```bash
python scripts/build_python.py --help
```
Expected: Shows help text with "Build and package an OpenEye SWIG project" (not maptitude-specific).

---

### Task 5: Add vrzn.toml and Remove scripts/version.py

**Files:**
- Create: `vrzn.toml`
- Delete: `scripts/version.py`

- [ ] **Step 1: Create vrzn.toml**

Create `vrzn.toml` in project root:

```toml
[[locations]]
file = "pyproject.toml"
type = "pyproject-version"

[[locations]]
file = "python/pyproject.toml"
type = "pyproject-version"

[[locations]]
file = "python/maptitude/__init__.py"
type = "python-dunder"

[[locations]]
file = "python/maptitude/__init__.py"
type = "python-version-info"

[[locations]]
file = "CMakeLists.txt"
type = "cmake-project"

[[locations]]
file = "include/maptitude/maptitude.h"
type = "c-define"
prefix = "MAPTITUDE"

[[locations]]
file = "swig/maptitude.i"
type = "c-define"
prefix = "MAPTITUDE"
```

- [ ] **Step 2: Delete scripts/version.py**

Remove `scripts/version.py`.

- [ ] **Step 3: Install and verify vrzn**

Run:
```bash
pip install vrzn
vrzn get
```
Expected: Shows all 7 locations with version `0.1.2` and status "ok" for each.

---

### Task 6: Update Python __init__.py

**Files:**
- Modify: `python/maptitude/__init__.py`

**Reference:** Template __init__.py at `/Users/johnss51/Development/cookiecutter/openeye-swig/{{cookiecutter.project_slug}}/python/{{cookiecutter.project_slug}}/__init__.py`

- [ ] **Step 1: Update _preload_shared_libs to cover macOS**

Replace the current `_preload_shared_libs()` function (lines 157-205) with the template version that covers both Linux and macOS:

```python
def _preload_shared_libs():
    """Preload OpenEye shared libraries so the C extension can find them.

    On Linux, auditwheel excludes OpenEye libraries from the wheel but the
    resulting RUNPATH does not include the OpenEye library directory.
    On macOS, @rpath references may not resolve without preloading.
    """
    import ctypes
    import sys
    if sys.platform not in ('linux', 'darwin'):
        return

    try:
        from . import _build_info
    except ImportError:
        return

    if getattr(_build_info, 'OPENEYE_LIBRARY_TYPE', 'STATIC') != 'SHARED':
        return

    try:
        from openeye import libs
        oe_lib_dir = libs.FindOpenEyeDLLSDirectory()
    except (ImportError, Exception):
        return

    if not os.path.isdir(oe_lib_dir):
        return

    ext = '.dylib' if sys.platform == 'darwin' else '.so'
    for f in sorted(os.listdir(oe_lib_dir)):
        if f.endswith(ext) or (ext == '.so' and '.so.' in f):
            try:
                ctypes.CDLL(os.path.join(oe_lib_dir, f), mode=ctypes.RTLD_GLOBAL)
            except OSError:
                pass

    pkg_dir = os.path.dirname(__file__)
    expected_libs = getattr(_build_info, 'OPENEYE_EXPECTED_LIBS', [])
    for lib_name in expected_libs:
        symlink = os.path.join(pkg_dir, lib_name)
        if os.path.islink(symlink):
            try:
                ctypes.CDLL(symlink, mode=ctypes.RTLD_GLOBAL)
            except OSError:
                pass
```

- [ ] **Step 2: Add _preload_bundled_libs function**

Add the following function after `_preload_shared_libs()`, before `_check_openeye_version()`:

```python
def _preload_bundled_libs():
    """Preload libraries bundled by auditwheel from the .libs directory.

    auditwheel repair bundles non-manylinux dependencies (e.g. libraries
    from FetchContent or system packages) into a ``<package>.libs/``
    directory next to the package. The bundled copies have hashed filenames
    and must be loaded before the C extension to satisfy its DT_NEEDED
    entries.

    Libraries may have inter-dependencies, so we do multiple passes
    until no new libraries can be loaded.
    """
    import sys
    if sys.platform != 'linux':
        return

    import ctypes
    pkg_name = __name__
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    site_dir = os.path.dirname(pkg_dir)
    for libs_name in (f'{pkg_name}.libs', f'.{pkg_name}.libs'):
        libs_dir = os.path.join(site_dir, libs_name)
        if not os.path.isdir(libs_dir):
            continue
        remaining = [
            os.path.join(libs_dir, f)
            for f in sorted(os.listdir(libs_dir))
            if '.so' in f
        ]
        # Multi-pass: keep retrying until no progress (handles dep ordering)
        while remaining:
            failed = []
            for lib_path in remaining:
                try:
                    ctypes.CDLL(lib_path, mode=ctypes.RTLD_GLOBAL)
                except OSError:
                    failed.append(lib_path)
            if len(failed) == len(remaining):
                break  # No progress, stop
            remaining = failed
```

- [ ] **Step 3: Update initialization sequence**

Change the initialization calls (currently around lines 208-216) to:

```python
# Create compatibility symlinks before loading the C extension
_ensure_library_compat()

# Preload OpenEye shared libraries (needed on Linux/macOS where
# library paths may not resolve automatically)
_preload_shared_libs()

# Preload bundled libraries from auditwheel .libs directory (Linux)
_preload_bundled_libs()

# Check OpenEye version on import
_check_openeye_version()
```

- [ ] **Step 4: Fix _ensure_library_compat regex**

In `_ensure_library_compat()`, change line 134:
```python
        match = re.match(r'(lib\w+?)(-[\d.]+)?(\.[\d.]*\w+)', expected_name)
```
To (add `$` anchor to match template):
```python
        match = re.match(r'(lib\w+?)(-[\d.]+)?(\.[\d.]*\w+)$', expected_name)
```

- [ ] **Step 5: Verify import works**

Run:
```bash
python -c "import maptitude; print(maptitude.__version__)"
```
Expected: `0.1.2`

---

### Task 7: Restructure Tests

**Files:**
- Modify: `tests/CMakeLists.txt` (make it a delegator)
- Create: `tests/cpp/CMakeLists.txt` (move content here)
- Delete: `tests/cpp/test_main.cpp`
- Create: `tests/python/conftest.py`

- [ ] **Step 1: Create tests/cpp/CMakeLists.txt**

Create `tests/cpp/CMakeLists.txt`:

```cmake
include(FetchContent)

FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(googletest)

add_executable(maptitude_tests
    test_unit_cell.cpp
    test_symop.cpp
    test_residue.cpp
    test_scattering_factors.cpp
    test_density_score_result.cpp
    test_grid_ops.cpp
    test_spatial_index.cpp
    test_scoring_helpers.cpp
)

target_link_libraries(maptitude_tests
    PRIVATE
        maptitude
        GTest::gtest_main
)

include(GoogleTest)
gtest_discover_tests(maptitude_tests)
```

Note: `test_main.cpp` is removed from the source list and replaced by linking `GTest::gtest_main`.

- [ ] **Step 2: Simplify tests/CMakeLists.txt**

Replace `tests/CMakeLists.txt` contents with:

```cmake
add_subdirectory(cpp)
```

- [ ] **Step 3: Delete test_main.cpp**

Remove `tests/cpp/test_main.cpp` (verified: contains only default gtest boilerplate).

- [ ] **Step 4: Create tests/python/conftest.py**

Create `tests/python/conftest.py`:

```python
"""Shared fixtures and configuration for maptitude Python tests."""

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


@pytest.fixture
def aspirin_mol():
    """Create an aspirin molecule (C9H8O4) for testing."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")
    return mol


@pytest.fixture
def ethanol_mol():
    """Create an ethanol molecule (C2H6O) for testing."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    return mol
```

- [ ] **Step 5: Build and run C++ tests**

Run:
```bash
cmake --preset debug && cmake --build build-debug && ctest --test-dir build-debug --output-on-failure
```
Expected: All C++ tests pass.

- [ ] **Step 6: Run Python tests**

Run:
```bash
pytest tests/python/ -v
```
Expected: All Python tests pass.

---

### Task 8: Restructure CMakePresets.json

**Files:**
- Modify: `CMakePresets.json`

- [ ] **Step 1: Restructure with hidden default preset**

Replace `CMakePresets.json` contents with:

```json
{
    "version": 6,
    "cmakeMinimumRequired": {
        "major": 3,
        "minor": 21,
        "patch": 0
    },
    "configurePresets": [
        {
            "name": "default",
            "hidden": true,
            "cacheVariables": {
                "OPENEYE_ROOT": "/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal",
                "Python3_EXECUTABLE": "/Users/johnss51/Applications/miniforge3/envs/main/bin/python"
            }
        },
        {
            "name": "debug",
            "displayName": "Debug",
            "inherits": "default",
            "binaryDir": "${sourceDir}/build-debug",
            "cacheVariables": {
                "CMAKE_BUILD_TYPE": "Debug"
            }
        },
        {
            "name": "release",
            "displayName": "Release",
            "inherits": "default",
            "binaryDir": "${sourceDir}/build-release",
            "cacheVariables": {
                "CMAKE_BUILD_TYPE": "Release"
            }
        }
    ],
    "buildPresets": [
        {
            "name": "debug",
            "configurePreset": "debug"
        },
        {
            "name": "release",
            "configurePreset": "release"
        }
    ]
}
```

- [ ] **Step 2: Verify presets work**

Run:
```bash
cmake --preset debug
```
Expected: Configures successfully using inherited OPENEYE_ROOT from hidden default preset.

---

### Deferred: CI/CD Workflow Alignment

The spec's Section 8 (CI/CD) is deferred to a follow-up task. Current CI works; alignment to
template patterns (GitHub Variables for hardcoded values, leaning on build_python.py for
delocate/RPATH) is a separate effort.
