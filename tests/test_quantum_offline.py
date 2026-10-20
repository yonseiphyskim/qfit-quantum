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
            return SimulatedAnnealingSampler().sample(
                bqm, num_reads=1000, num_sweeps=1000, seed=20261020)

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
