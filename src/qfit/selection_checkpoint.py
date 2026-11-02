"""Final ligand selection checkpoints. Resume never constructs a remote sampler.

No pickle or credentials are stored. Candidate arrays are lossless; input/code
hashes and exact BQM equality bind every saved response to its original geometry.
"""
import hashlib
import io
import json
import logging
import math
import os
from itertools import chain
from pathlib import Path
import tempfile

import dimod
import numpy as np

logger = logging.getLogger(__name__)


def validate_sample_energies(bqm, samples):
    """Verify saved energies without changing samples, energies or their order.

    Keep the normal BQM check. On failure, require the CPU SA Ising conversion
    and sequential field/coupler accumulation to explain the discrepancy, as
    in the archived benchmark verifier. A forward-error bound alone is not
    sufficient. No sampler is constructed and no alternate best read is chosen.
    """
    exact = bqm.energies(samples)
    recorded = samples.record.energy
    if not len(recorded) or not np.isfinite(recorded).all() or not np.isfinite(exact).all():
        raise ValueError("Checkpoint sample energies must be nonempty and finite")
    if np.allclose(exact, recorded, atol=1e-8, rtol=1e-10):
        return
    if bqm.vartype != dimod.BINARY:
        raise ValueError("Checkpoint sample energy mismatch")

    # Match SimulatedAnnealingSampler's conversion, not the cached bqm.spin
    # view, whose floating-point offset can be accumulated differently.
    spin = bqm.change_vartype(dimod.SPIN, inplace=False)
    h, (i, j, couplers), offset = spin.to_numpy_vectors(
        variable_order=list(samples.variables))
    reproduced = []
    for row in samples.record.sample:
        x = 2 * row.astype(np.float64) - 1
        terms = np.concatenate([x * h, x[i] * couplers * x[j]])
        reproduced.append(float((np.cumsum(terms)[-1] if len(terms) else 0) + offset))
    error = float(np.max(np.abs(np.asarray(reproduced) - recorded)))
    tolerance = 8 * np.spacing(max(abs(offset), 1.0))
    if not np.isfinite(error) or error > tolerance:
        raise ValueError("Checkpoint sample energy mismatch: SA accumulation not reproduced")

    term_count = len(h) + len(couplers) + 1
    eps = np.finfo(np.float64).eps
    if term_count * eps >= 1:
        raise ValueError("Checkpoint sample energy mismatch: unbounded summation error")
    gamma = term_count * eps / (1 - term_count * eps)
    bound = gamma * (sum(abs(h)) + sum(abs(couplers)) + abs(offset)
                     + sum(abs(v) for v in bqm.linear.values())
                     + sum(abs(v) for v in bqm.quadratic.values()))
    drift = float(np.max(np.abs(recorded - exact)))
    if not np.isfinite(bound) or drift > bound:
        raise ValueError("Checkpoint sample energy mismatch: summation bound exceeded")

    selected = samples.first.sample
    stable = math.fsum(chain(
        [bqm.offset],
        (v * selected[k] for k, v in bqm.linear.items()),
        (v * selected[u] * selected[w] for (u, w), v in bqm.quadratic.items())))
    if stable - float(exact.min()) > 1e-9:
        raise ValueError("Checkpoint sample energy mismatch: best read changed")
    logger.info("Verified saved SA summation roundoff: drift=%g, reconstruction=%g, bound=%g",
                drift, error, bound)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_write(path, data):
    path = Path(path)
    fd, temporary = tempfile.mkstemp(prefix=".pending-", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def write_json(path, value):
    atomic_write(path, json.dumps(value, indent=2, allow_nan=False).encode())


def context(qfit):
    options = {key: value for key, value in vars(qfit.options).items()
               if key not in {"directory", "selection_checkpoint", "resume_checkpoint"}}
    inputs = {}
    for key in ("structure", "map", "cif_file"):
        value = options.get(key)
        if value and Path(value).is_file():
            inputs[key] = digest(value)
    source = Path(__file__).parent
    return {"options": options, "inputs": inputs,
            "code": {name: digest(source / name) for name in
                     ("qfit.py", "solvers.py", "selection_checkpoint.py")}}


class SelectionCheckpoint:
    def __init__(self, path, replay=False):
        self.path = Path(path)
        self.replay = replay
        self.call = 0

    @classmethod
    def create(cls, path, qfit):
        checkpoint = cls(path)
        checkpoint.path.mkdir(parents=True, exist_ok=False)
        arrays = io.BytesIO()
        np.savez_compressed(arrays, coordinates=np.asarray(qfit._coor_set),
                            b_factors=np.asarray(qfit._bs), models=qfit._models,
                            target=qfit._target, occupancies=qfit._occupancies,
                            ligand_coordinates=qfit.ligand.coor, ligand_b=qfit.ligand.b,
                            voxel_volume=qfit._voxel_volume)
        atomic_write(checkpoint.path / "candidates.npz", arrays.getvalue())
        # Publish the manifest last: incomplete writes cannot be resumed.
        write_json(checkpoint.path / "manifest.json", {
            "schema": 1, "context": context(qfit),
            "candidates_sha256": digest(checkpoint.path / "candidates.npz")})
        return checkpoint

    @classmethod
    def open(cls, path, qfit):
        checkpoint = cls(path, replay=True)
        manifest = json.loads((checkpoint.path / "manifest.json").read_text())
        if manifest.get("schema") != 1 or manifest["context"] != context(qfit):
            raise ValueError("Checkpoint input/options/code mismatch; no solver call allowed")
        if manifest["candidates_sha256"] != digest(checkpoint.path / "candidates.npz"):
            raise ValueError("Checkpoint candidate checksum mismatch")
        with np.load(checkpoint.path / "candidates.npz", allow_pickle=False) as saved:
            qfit._coor_set = list(saved["coordinates"])
            qfit._bs = list(saved["b_factors"])
            qfit._models = saved["models"]
            qfit._target = saved["target"]
            qfit._occupancies = saved["occupancies"]
            qfit._voxel_volume = float(saved["voxel_volume"])
            qfit.ligand.coor = saved["ligand_coordinates"]
            qfit.ligand.b = saved["ligand_b"]
        return checkpoint

    def sample(self, bqm, factory, kwargs):
        self.call += 1
        instance_path = self.path / f"call_{self.call:03d}.bqm"
        response_path = self.path / f"call_{self.call:03d}.response.json"
        if self.replay:
            # Missing or mismatched responses fail closed. Never call factory.
            with instance_path.open("rb") as stream:
                original = dimod.BinaryQuadraticModel.from_file(stream)
            if not bqm.is_equal(original):
                raise ValueError("Checkpoint BQM mismatch; no solver call allowed")
            response = json.loads(response_path.read_text())
            if response["bqm_sha256"] != digest(instance_path):
                raise ValueError("Checkpoint response belongs to another BQM")
            manifest_hash = digest(self.path / "manifest.json")
            if response["manifest_sha256"] != manifest_hash:
                raise ValueError("Checkpoint response belongs to another geometry")
            samples = dimod.SampleSet.from_serializable(response["samples"])
            if set(samples.variables) != set(bqm.variables):
                raise ValueError("Checkpoint sample variable mismatch")
            if not np.isin(samples.record.sample, [0, 1]).all():
                raise ValueError("Checkpoint sample must be binary")
            validate_sample_energies(bqm, samples)
            return samples
        with bqm.to_file() as stream:
            atomic_write(instance_path, stream.read())
        sampler = factory()
        try:
            samples = sampler.sample(bqm, **kwargs)
            samples.resolve()
            write_json(response_path, {
                "bqm_sha256": digest(instance_path),
                "manifest_sha256": digest(self.path / "manifest.json"),
                "samples": samples.to_serializable()})
            return samples
        finally:
            if hasattr(sampler, "close"):
                sampler.close()
