# Docker and compatibility tests

The container targets **Linux x86_64 / `linux/amd64`**, with Python 3.12.
On Apple Silicon use amd64 emulation (Docker Desktop or an equivalent engine).
SCIP 9.1 is unavailable in the conda-forge Linux ARM64 channel, so this is
not a native ARM64 image.

From the extracted submission source or repository root (the source identifier
below is the one supplied with this ZIP; replace it with the actual full Git
commit when working from a different checkout):

```bash
docker build --platform linux/amd64 \
  --build-arg QFIT_VERSION=0.0.0+local \
  --build-arg VCS_REF=700ca34 \
  -t qfit-quantum:local .
docker run --rm --platform linux/amd64 qfit-quantum:local
docker run --rm --platform linux/amd64 --network none \
  qfit-quantum:local sh scripts/test_offline.sh
```

For a release, replace `QFIT_VERSION` with its Python package version. Without
Git metadata or a supplied version, source archives report `0.0.0+archive`;
they do not claim to be an upstream release. The image records `VCS_REF` in
its OCI revision label. Record the image ID alongside experiment outputs.

The root Dockerfile is also used by `.devcontainer/devcontainer.json` and
GitHub Actions. `environment.docker.yml` pins Python, NumPy, SciPy, CVXPY,
SCIP, CCTBX, RDKit, ECOS and D-Wave to the tested versions. Other transitive
packages and OS packages are resolved at build time; this is a controlled
environment, not a claim of bit-for-bit reproducible rebuilds.

The dependency limits address two reproduced import/I/O failures:

- CVXPY 1.8+ imported NumPy 2-only internals in a NumPy 1.26 environment.
  Package and environment specifications use CVXPY 1.7.x for both NumPy
  generations; the Docker image fixes CVXPY at 1.7.1.
- NumPy 2.5 triggered an incompatible dtype deprecation in the CCTBX MRC
  reader. NumPy is bounded below 2.5; the image uses 2.4.6.

## Run a classical ligand calculation

Put the input map and structure in a directory, then mount that directory:

```bash
mkdir -p output
docker run --rm --platform linux/amd64 --network none \
  --user "$(id -u):$(id -g)" \
  -v "$PWD/input:/input:ro" -v "$PWD/output:/output" -w /output \
  qfit-quantum:local qfit_ligand /input/map.mtz /input/model.pdb A,10 \
  --label FWT,PHIFWT --smiles 'YOUR_LIGAND_SMILES' --mode classical
```

Replace the selection, map labels and SMILES with the actual ligand's values.
The image defaults to `qfit_ligand --help`. It includes the runtime dependencies
for qFit, but **does not include Phenix**. Final Phenix refinement requires a
separately installed, appropriately licensed Phenix environment.

## What the tests establish

`sh scripts/test_offline.sh` runs the core suite, numerical regressions, map
I/O/scaling, installed entry points, a real 3NM0 ligand fixture, a synthetic
ZXI fixture, and the quantum-mode pipeline with local simulated annealing.
The suite also includes checkpoint replay, refinement retry, single-seed SA,
occupancy rounding, common-mask evaluation and strain adapter tests.
Strain chemistry tests require the optional dependencies below; without them
pytest reports those tests as skipped.

```bash
python -m pip install -r scripts/strain/requirements.txt
```

The local simulated-annealing pipeline verifies QUBO construction and pipeline I/O, **not a D-Wave or
QPU experiment**. SCIP and ECOS_BB are checked against a known MIQP optimum.

Native testing after environment setup:

```bash
python -m pip install . pytest hypothesis pytest-timeout
python -m pip check
sh scripts/test_offline.sh
```

Live tests are marked `dwave` and skipped by default, even if credentials exist.
To intentionally submit jobs, configure D-Wave outside the image, ensure solver
quota is available, and explicitly opt in, for example:

```bash
python -m pytest tests/test_solvers.py -m dwave --run-dwave
```

Never bake credentials into images or commit them. The legacy protein QUBO
integration suite also requires this opt-in and is outside this repository's
published ligand scope. Passing the offline suite does not establish live
service availability, native Linux ARM64 support, or reproduction of all
135 X-ray and 15 cryo-EM cases across all three methods.
