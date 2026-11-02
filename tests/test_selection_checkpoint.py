"""Checkpoint failure injection; all responses are synthetic local test data."""
from types import SimpleNamespace
import json
import math
import dimod
import numpy as np
import pytest
from qfit.selection_checkpoint import SelectionCheckpoint, validate_sample_energies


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


@pytest.mark.parametrize("damage", ["candidates", "options", "code", "bqm", "response_binding", "energy", "missing_response"])
def test_corruption_fails_without_cloud(tmp_path, damage):
    qfit, cp, bqm = saved(tmp_path)
    response = cp.path / "call_001.response.json"
    if damage == "candidates":
        with (cp.path / "candidates.npz").open("ab") as stream:
            stream.write(b"corrupt")
    elif damage == "options":
        qfit.options.mode = "classical"
    elif damage == "code":
        manifest = cp.path / "manifest.json"
        data = json.loads(manifest.read_text())
        data['context']['code']['solvers.py'] = '0' * 64
        manifest.write_text(json.dumps(data))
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


def cancellation_fixture():
    """A small dense QUBO with CPU SA cancellation at a near-zero energy.

    Synthetic coefficients only; no benchmark structures or cloud responses.
    SA's sequential Ising sum and the direct binary sum differ above 1e-8.
    """
    rng = np.random.default_rng(0)
    bqm = dimod.BQM.from_qubo(rng.normal(size=(48, 48)) * 1e5)
    rows = rng.integers(0, 2, (12, 48))
    order = list(range(48))
    best = rows[bqm.energies((rows, order)).argmin()]
    bqm.offset = -math.fsum(
        [v * int(best[k]) for k, v in bqm.linear.items()]
        + [v * int(best[u]) * int(best[w]) for (u, w), v in bqm.quadratic.items()])
    spin = bqm.change_vartype(dimod.SPIN, inplace=False)
    fields, (i, j, couplers), offset = spin.to_numpy_vectors(variable_order=order)
    energies = []
    for row in rows:
        x = 2 * row.astype(float) - 1
        # CPU sampler accumulates fields first, then couplers, then the offset.
        terms = list(x * fields) + list(x[i] * couplers * x[j])
        energies.append(sum(terms) + offset)
    samples = dimod.SampleSet.from_samples((rows, order), dimod.BINARY, energies)
    assert not np.allclose(bqm.energies(samples), samples.record.energy,
                           atol=1e-8, rtol=1e-10)
    return bqm, samples


def test_sa_roundoff_replay_preserves_response_and_best_read(tmp_path):
    bqm, samples = cancellation_fixture()
    original = samples.record.copy()
    original_first = dict(samples.first.sample)
    cp = SelectionCheckpoint.create(tmp_path / 'cp', model())
    class RecordedSampler:
        def sample(self, *args, **kwargs):
            return samples
    cp.sample(bqm, RecordedSampler, {})
    before = {p.name: p.read_bytes() for p in cp.path.iterdir()}
    restored = SelectionCheckpoint.open(cp.path, model()).sample(bqm, forbidden, {})
    np.testing.assert_array_equal(restored.record, original)
    assert dict(restored.first.sample) == original_first
    assert before == {p.name: p.read_bytes() for p in cp.path.iterdir()}


def test_roundoff_does_not_admit_unexplained_energy_changes():
    bqm, samples = cancellation_fixture()
    samples.record.energy[:] += .001
    with pytest.raises(ValueError, match='SA accumulation not reproduced'):
        validate_sample_energies(bqm, samples)


@pytest.mark.parametrize('energy', [float('nan'), float('inf'), -float('inf')])
def test_nonfinite_saved_energy_is_rejected(energy):
    bqm = dimod.BQM.from_qubo({(0, 0): -1})
    samples = dimod.SampleSet.from_samples([{0: 1}], dimod.BINARY, [energy])
    with pytest.raises(ValueError, match='finite'):
        validate_sample_energies(bqm, samples)
