"""Quantum-mode pipeline wiring with a local sampler; not a QPU experiment."""
from pathlib import Path
import sys

from dwave.samplers import SimulatedAnnealingSampler
import numpy as np

from qfit.command_line.qfit_ligand import main
from qfit.structure import Structure
from qfit.utils.mock_utils import create_fmodel


def test_quantum_ligand_pipeline_offline(tmp_path, monkeypatch):
    data = Path(__file__).parent / "data"
    mtz = create_fmodel(str(data / "ZXI_complex_multiconf.pdb"), 1.3,
                       str(tmp_path / "input.mtz"))
    calls = []

    class LocalSampler:
        def sample(self, bqm, **kwargs):
            calls.append(len(bqm.variables))
            result = SimulatedAnnealingSampler().sample(
                bqm, num_reads=1000, num_sweeps=1000, seed=20261020)
            result.info["provenance"] = "Synthetic offline recovery test; not a D-Wave result"
            return result

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("qfit.solvers.LeapHybridSampler", LocalSampler)
    monkeypatch.setattr(sys, "argv", [
        "qfit_ligand", mtz, str(data / "ZXI_complex_single.pdb"), "A,10",
        "--smiles", "c1cc(ccc1CN)I", "--resolution", "1.3",
        "--label", "FWT,PHIFWT", "--rmsd-cutoff", "0.1", "--mode", "quantum",
    ])
    main()
    assert calls and all(n > 0 for n in calls)
    output = tmp_path / "multiconformer_ligand_bound_with_protein.pdb"
    model = Structure.fromfile(str(output))
    ligand = model.extract("resn", "ZXI")
    assert len(ligand.coor) > 0
    assert np.isfinite(model.coor).all()
    occupancies = [ligand.extract("altloc", altloc).q[0]
                   for altloc in np.unique(ligand.altloc)]
    assert all(0 < q <= 1 for q in occupancies)
    assert sum(occupancies) <= 1.01
    assert len(model.coor) > len(ligand.coor)

    # Resume must bypass both candidate generation and remote sampler creation.
    from qfit.qfit import QFitLigand
    from qfit.selection_checkpoint import SelectionCheckpoint
    import pytest
    def forbidden(*args, **kwargs):
        raise AssertionError("Resume attempted candidate generation or cloud access")
    original_args = sys.argv[:]
    # Fail the initial submission path after its local response is durably saved.
    real_sample = SelectionCheckpoint.sample
    def fail_after_save(self, *args, **kwargs):
        real_sample(self, *args, **kwargs)
        raise RuntimeError("injected interruption after response save")
    monkeypatch.setattr(SelectionCheckpoint, "sample", fail_after_save)
    monkeypatch.setattr(sys, "argv", original_args + ["-d", str(tmp_path / "failed_initial")])
    with pytest.raises(RuntimeError, match="after response save"):
        main()
    failed_checkpoint = tmp_path / "failed_initial/selection_checkpoint"
    assert (failed_checkpoint / "call_001.response.json").is_file()
    monkeypatch.setattr(SelectionCheckpoint, "sample", real_sample)
    monkeypatch.setattr(QFitLigand, "run", forbidden)
    monkeypatch.setattr("qfit.solvers.LeapHybridSampler", forbidden)
    monkeypatch.setattr(sys, "argv", original_args + ["--resume-checkpoint", str(failed_checkpoint),
                                                     "-d", str(tmp_path / "recovered_initial")])
    main()
    assert (tmp_path / "recovered_initial" / output.name).is_file()
    checkpoint = tmp_path / "selection_checkpoint"
    checkpoint_before = {p.name: p.read_bytes() for p in checkpoint.iterdir()}
    monkeypatch.setattr(sys, "argv", original_args + ["--resume-checkpoint", str(checkpoint),
                                                     "-d", str(tmp_path / "resumed")])
    main()
    assert output.read_bytes() == (tmp_path / "resumed" / output.name).read_bytes()
    assert (tmp_path / "multiconformer_ligand_only.pdb").read_bytes() == (
        tmp_path / "resumed/multiconformer_ligand_only.pdb").read_bytes()

    # Simulate termination immediately after the persisted response is read,
    # before filtering/output. A new process/run can still finish offline.
    real_sample = SelectionCheckpoint.sample
    def interrupted(self, *args, **kwargs):
        real_sample(self, *args, **kwargs)
        raise RuntimeError("injected post-response interruption")
    monkeypatch.setattr(SelectionCheckpoint, "sample", interrupted)
    monkeypatch.setattr(sys, "argv", original_args + ["--resume-checkpoint", str(checkpoint),
                                                     "-d", str(tmp_path / "interrupted")])
    with pytest.raises(RuntimeError, match="injected"):
        main()
    monkeypatch.setattr(SelectionCheckpoint, "sample", real_sample)
    monkeypatch.setattr(sys, "argv", original_args + ["--resume-checkpoint", str(checkpoint),
                                                     "-d", str(tmp_path / "recovered")])
    main()
    assert output.read_bytes() == (tmp_path / "recovered" / output.name).read_bytes()
    assert checkpoint_before == {p.name: p.read_bytes() for p in checkpoint.iterdir()}
    assert len(calls) == 2
