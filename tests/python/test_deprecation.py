"""Tests for maptitude's retirement: the import warning and parity with vallis."""

import pathlib
import subprocess
import sys

import pytest

import maptitude

_ASSET_DIR = pathlib.Path(__file__).parent.parent / "assets" / "mapq"


@pytest.fixture
def rscc_inputs():
    """Return the 1d26 model, its observed map and a calculated map at 1.60 A."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(str(_ASSET_DIR / "1d26.cif"))
    oechem.OEReadMolecule(ifs, mol)
    ifs.close()

    obs = maptitude.read_map(_ASSET_DIR / "1d26_2fofc.ccp4").grid
    edges = maptitude.get_unit_cell(obs)
    cell = maptitude.UnitCell(edges.a, edges.b, edges.c, 90.0, 90.0, 90.0)
    calc = maptitude.fc_density(mol, obs, 1.60, cell)
    return mol, obs, calc


def test_import_warns_and_names_the_replacements():
    result = subprocess.run(
        [sys.executable, "-W", "error::DeprecationWarning", "-c", "import maptitude"],
        capture_output=True, text=True)
    assert result.returncode != 0
    assert "vallis.bio.density" in result.stderr
    assert "vallis.chem.grid" in result.stderr


def test_maptitude_and_vallis_score_the_same(rscc_inputs):
    density = pytest.importorskip("vallis.bio.density")
    mol, obs, calc = rscc_inputs
    assert maptitude.rscc(mol, obs, 1.60, calc_grid=calc).overall == pytest.approx(
        density.rscc(mol, obs, 1.60, calc_grid=calc).overall, rel=1e-12)
