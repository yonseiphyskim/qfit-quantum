"""Checkpoint failure injection; all responses are synthetic local test data."""
from types import SimpleNamespace
import json
import dimod
import numpy as np
import pytest
from qfit.selection_checkpoint import SelectionCheckpoint


def model():
    return SimpleNamespace(options=SimpleNamespace(directory="unused", mode="quantum"),
        _coor_set=[np.array([[1.123456789, 2, 3]])], _bs=[np.array([17.123456789])],
        _models=np.array([[1., 2.]]), _target=np.array([2., 3.]),
        _occupancies=np.array([.4]), _voxel_volume=1.,
        ligand=SimpleNamespace(coor=np.array([[1., 2., 3.]]), b=np.array([17.])))


def forbidden():
    pytest.fail("Remote sampler constructor called")


class LocalSampler:
    def sample(self, bqm, **kwargs):
        return dimod.ExactSolver().sample(bqm)


def saved(tmp_path):
    qfit = model()
    cp = SelectionCheckpoint.create(tmp_path / "cp", qfit)
    bqm = dimod.BQM.from_qubo({(0, 0): -1., (1, 1): 2.})
    cp.sample(bqm, LocalSampler, {})
    return qfit, cp, bqm


def test_lossless_arrays_and_failed_submission(tmp_path):
    qfit = model()
    cp = SelectionCheckpoint.create(tmp_path / "cp", qfit)
    class Failure:
        def sample(self, *args, **kwargs):
            raise RuntimeError("injected submission failure")
    bqm = dimod.BQM.from_qubo({(0, 0): -1.})
    with pytest.raises(RuntimeError):
        cp.sample(bqm, Failure, {})
    restored = model()
    restored._coor_set = []
    replay = SelectionCheckpoint.open(cp.path, restored)
    assert np.array_equal(restored._coor_set, qfit._coor_set)
    assert np.array_equal(restored._bs, qfit._bs)
    with pytest.raises(FileNotFoundError):
        replay.sample(bqm, forbidden, {})
    with pytest.raises(FileExistsError):
        SelectionCheckpoint.create(cp.path, qfit)


@pytest.mark.parametrize("damage", ["candidates", "options", "bqm", "response_binding", "energy", "missing_response"])
def test_corruption_fails_without_cloud(tmp_path, damage):
    qfit, cp, bqm = saved(tmp_path)
    response = cp.path / "call_001.response.json"
    if damage == "candidates":
        with (cp.path / "candidates.npz").open("ab") as stream:
            stream.write(b"corrupt")
    elif damage == "options":
        qfit.options.mode = "classical"
    elif damage == "bqm":
        bqm.add_variable(0, .25)
    elif damage == "missing_response":
        response.unlink()
    else:
        data = json.loads(response.read_text())
        if damage == "response_binding":
            data["manifest_sha256"] = "wrong"
        else:
            samples = dimod.SampleSet.from_serializable(data["samples"])
            samples.record.energy[:] += 1
            data["samples"] = samples.to_serializable()
        response.write_text(json.dumps(data))
    with pytest.raises((ValueError, FileNotFoundError)):
        replay = SelectionCheckpoint.open(cp.path, qfit)
        replay.sample(bqm, forbidden, {})


def test_clash_filter_keeps_matching_occupancies_and_b_factors():
    from qfit.qfit import QFitLigand
    qfit = QFitLigand.__new__(QFitLigand)
    qfit.options = SimpleNamespace(mode="classical", threshold=.2,
        _ligand_cardinality=3, ligand_bic=False, ligand_rmsd=False)
    qfit._coor_set = [np.array([[i, 0., 0.]]) for i in (1., 2., 3.)]
    qfit._bs = [np.array([i]) for i in (11., 22., 33.)]
    qfit._occupancies = np.array([.2, .3, .4])
    qfit.ligand = SimpleNamespace(coor=None, b=None)
    qfit._solve_miqp = lambda **kwargs: None
    qfit._save_intermediate = lambda **kwargs: None
    qfit._sym_mate_cd = lambda: qfit.ligand.coor[0, 0] == 2.
    qfit.finish_selection()
    assert np.array_equal(qfit._occupancies, [.2, .4])
    assert np.array_equal(qfit._bs, [[11.], [33.]])
    assert np.array_equal(qfit._coor_set, [[[1., 0., 0.]], [[3., 0., 0.]]])


def test_cryo_cardinality_is_resolved_before_checkpoint_restore():
    from qfit.command_line.qfit_ligand import _apply_mode
    from qfit.qfit import QFitOptions
    from qfit.solvers import available_qubo_solvers
    options = QFitOptions()
    options.cryo_em_ligand = True
    args = SimpleNamespace(mode='quantum', qubo_solver=next(iter(available_qubo_solvers)))
    _apply_mode(args, options)
    assert options._ligand_cardinality == 2
