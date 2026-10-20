"""Exercise Fisher transforms with real map density, including NumPy 2."""
from types import SimpleNamespace

import numpy as np
import pytest

from qfit.structure import Structure
from qfit.validator import Validator
from qfit.xtal.transformer import get_transformer
from qfit.xtal.volume import XMap, GridParameters, Resolution
from qfit.xtal.unitcell import UnitCell


def test_fisher_transforms(tmp_path):
    from pathlib import Path
    pdb = Path(__file__).parents[1] / "data" / "ZXI_complex_single.pdb"
    structure = Structure.fromfile(str(pdb))
    xmap = XMap(np.zeros((48, 48, 48)), GridParameters(0.5),
                unit_cell=UnitCell(24, 24, 24, 90, 90, 90),
                resolution=Resolution(high=1.3))
    get_transformer("qfit", structure, xmap, simple=True).density()
    xmap.array += np.random.default_rng(19).normal(0, 0.1, xmap.array.shape)
    validator = Validator(xmap, SimpleNamespace(high=1.3), str(tmp_path))
    before = xmap.array.copy()
    corr = validator.rscc(structure)
    z = validator.fisher_z(structure)
    assert np.isfinite(z)
    assert z == pytest.approx(np.arctanh(corr), abs=1e-10)
    same = validator.fisher_z_difference(structure, structure)
    assert same == pytest.approx(0, abs=1e-10)
    moved = structure.copy()
    moved.coor = moved.coor + np.array([0.4, 0, 0])
    difference = validator.fisher_z_difference(structure, moved)
    assert np.isfinite(difference)
    assert difference < 0
    assert validator.fisher_z_difference(moved, structure) == pytest.approx(-difference)
    np.testing.assert_array_equal(xmap.array, before)
