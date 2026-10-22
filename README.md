# qFit-Quantum

[![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)

**qFit-Quantum** is an extension of [qFit](https://github.com/ExcitedStates/qfit-3.0) that replaces the classical Mixed-Integer Quadratic Programming (MIQP) occupancy solver with a Quadratic Unconstrained Binary Optimization (QUBO) formulation, solved on D-Wave's quantum–classical hybrid hardware.

qFit is a suite of programs for modeling multiconformer protein structures from X-ray crystallography and cryo-EM density maps. In the multiconformer optimization pipeline, choosing which candidate conformers to include and assigning their occupancies is a discrete combinatorial problem. qFit-Quantum reformulates this final selection step as a QUBO and submits it to a quantum-annealing hybrid solver, providing a quantum-compatible backend for ligand multiconformer modeling.

## What's Different from qFit-3.0

The original qFit-3.0 solves the conformer-selection problem with a two-stage **QP → MIQP** pipeline. The MIQP uses hard constraints (total occupancy ≤ 1, minimum occupancy, cardinality limit) and is NP-hard, with computational cost that grows rapidly as the number of candidate conformers increases.

qFit-Quantum replaces only the final discrete-selection stage with a **QP → QUBO** pipeline:

1. **QUBO formulation.** Continuous occupancy weights are discretized via unary encoding (`w_i = Δ · Σ_k y_ik` with `K = 10` and `Δ = 0.1`). The MIQP inequality constraints (total occupancy ≤ 1, upper/lower occupancy bounds, cardinality) are converted to equality constraints with non-negative slack variables and incorporated into the objective as quadratic penalty terms (λ₁–λ₄ = 100). The resulting QUBO matrix is symmetrized via `Q ← (Q + Qᵀ)/2`.

2. **Hybrid quantum–classical optimization.** The QP stage is solved classically with [CVXPY](https://www.cvxpy.org); only the final discrete selection is delegated to D-Wave's [LeapHybridSampler](https://docs.dwavesys.com/docs/latest/c_solver_parameters.html), which combines classical decomposition with quantum-annealing subroutines.

3. **Paired benchmark.** The published runs generated candidate pools independently and did not use ligand BIC selection. The comparison changes formulation, occupancy discretization, and solver together; it does not isolate a quantum speedup. Current code implements the paper's printed squared penalties with ten 0.1 cardinality slack bits (31N+20 variables). It is distinct from the recovered historical implementation. See [reproducibility](docs/reproducibility.md).

**Reproducibility status (2026-10-22).** The archived 83-entry table reproduces the published counts, but a source-data audit identified incompatible RSCC aggregation (classical whole-structure means versus quantum ligand values), an EDIA-like/EDIAm mismatch, and strain aggregation inconsistencies. The historical cardinality coefficients also differ from the printed penalty equation. Published directional counts are not validated like-for-like ligand comparisons. Historical evidence is preserved separately from corrected code and new evaluations; see [the audit and version policy](docs/reproducibility.md).

Key code changes are localized to `src/qfit/solvers.py` (QUBO coefficient assembly, D-Wave integration, MIQP port from qfit-3.0) and `src/qfit/qfit.py` (solver dispatch and BIC loop). A `--mode` flag selects between the two backends (see [Usage](#usage)).

Implementation details for map scaling, QUBO coefficient construction, penalty weights, unary encoding, and slack bit-widths are documented in [docs/qubo_formulation.md](docs/qubo_formulation.md).

> **Scope.** This repository is intentionally limited to **ligand** multiconformer modeling (X-ray and cryo-EM). Full-protein modeling with `qfit_protein` is outside the scope of this repository: it invokes the QUBO solver per residue and consumes excessive solver time on the hybrid backend, and is not part of the accompanying paper. For protein-level multiconformer modeling, see the original [qFit-3.0 repository](https://github.com/ExcitedStates/qfit-3.0).

## Citation

If you use qFit-Quantum, please cite:

> **QUBO-Based Conformer Selection with Quantum-Classical Hybrid Optimization for Multiconformer Ligand Modeling**
>
> Jiyun Lee, Haeseong Kim, Junho Lee, Joonsuk Huh  
> [arXiv:2610.29058v1](https://arxiv.org/abs/2610.29058v1) (2026)

Please also cite the original qFit papers:

- [Wankowicz SA et al. Uncovering Protein Ensembles: Automated Multiconformer Model Building for X-ray Crystallography and Cryo-EM. eLife (2024)](https://doi.org/10.7554/eLife.90606.3)
- [Riley BT et al. qFit 3: Protein and ligand multiconformer modeling for X-ray crystallographic and single-particle cryo-EM density maps. Protein Sci. 30, 270–285 (2021)](https://dx.doi.org/10.1002/pro.4001)
- [van Zundert GCP et al. qFit-ligand Reveals Widespread Conformational Heterogeneity of Drug-Like Molecules in X-Ray Electron Density Maps. J. Med. Chem. 61, 11183–11198 (2018)](https://dx.doi.org/10.1021/acs.jmedchem.8b01292)
- [Keedy DA, Fraser JS, van den Bedem H. Exposing Hidden Alternative Backbone Conformations in X-ray Crystallography Using qFit. PLoS Comput. Biol. 11, e1004507 (2015)](https://dx.doi.org/10.1371/journal.pcbi.1004507)

Because this software relies on CVXPY, please also cite:
- [Agrawal et al. A Rewriting System for Convex Optimization Problems. J. Control and Decision (2018)](https://arxiv.org/abs/1709.04494)
- [Diamond & Boyd. CVXPY: A Python-Embedded Modeling Language for Convex Optimization. JMLR (2016)](https://www.jmlr.org/papers/volume17/15-408/15-408.pdf)

Because this software also relies on D-Wave Ocean tools, please cite the relevant D-Wave/Ocean documentation when appropriate.

## Installation

For a tested Linux container, offline tests, and VS Code setup, see
[Docker and compatibility tests](docs/docker.md).

### 1. Clone and create the environment

```bash
git clone https://github.com/yonseiphyskim/qfit-quantum.git
cd qfit-quantum
mamba env create -f environment.yml
mamba activate qfit-quantum
pip install .
```

### 2. Configure D-Wave access

A [D-Wave Leap](https://cloud.dwavesys.com/leap/) account is required to run the QUBO solver. After creating an account, configure your API token:

```bash
dwave config create
```

You will be prompted for your API token and endpoint. Verify your setup with:

```bash
dwave ping
```

For details, see the [D-Wave Ocean documentation](https://docs.ocean.dwavesys.com/en/stable/overview/install.html).

### Manual environment (advanced)

If you prefer to manage dependencies manually, qFit-Quantum requires:

- [Python 3.9+](https://python.org)
- [numpy](https://numpy.org), [scipy](https://scipy.org)
- [cvxpy](https://www.cvxpy.org)
- [dimod](https://docs.ocean.dwavesys.com/en/stable/docs_dimod/), [dwave-system](https://docs.ocean.dwavesys.com/en/stable/docs_system/sdk_index.html)

### Troubleshooting

#### Installation

Use `environment.yml` to install a compatible dependency combination. In particular,
CVXPY 1.8+ can fail with NumPy 1.26, and NumPy 2.5 is incompatible with the tested
CCTBX MRC reader. Rebuilding qFit alone does not resolve these dependency errors.

After correcting the environment, rebuild the extension if a NumPy ABI error remains:

```bash
rm -rf build/
python -m pip install setuptools setuptools_scm wheel
python -m pip install --force-reinstall --no-deps --no-cache-dir --no-build-isolation .
```

If `mamba` is not available on your system, replace it with `conda` in the install command above:

```bash
conda env create -f environment.yml
conda activate qfit-quantum
```

#### Refinement and Phenix

`phenix.composite_omit_map` may fail with `Multiple equally suitable arrays of R-free flags found` when the structure factor file contains duplicate R-free flag columns (e.g. `R-free-flags` and `R-free-flags-1`). Specify which column to use explicitly:

```bash
phenix.composite_omit_map model.pdb data.mtz \
    omit_type=refine \
    xray_data.r_free_flags.label="R-free-flags"
```

For larger structures (e.g. homodimers, multi-chain asymmetric units), `phenix.composite_omit_map` will create many intermediate `tmp_omit_*` directories — 50–80 is normal for a 700-residue asymmetric unit. The job is not stuck; let it finish.

The post-processing refinement scripts (`scripts/post/qfit_final_refine_ligand.sh`, `qfit_final_refine_cryoem_ligand.sh`) require both Phenix and the qFit conda environment to be active at the same time, and they expect specific input filenames in the current working directory:

```bash
source /path/to/phenix/phenix_env.sh        # provides $PHENIX and phenix.* commands
conda activate qfit-quantum                 # provides `remove_duplicates`
cd /path/to/your/working/directory          # must contain:
                                            #   multiconformer_ligand_bound_with_protein.pdb
                                            #   multiconformer_ligand_only.pdb
qfit_final_refine_ligand.sh <data>.mtz      # X-ray
# or
qfit_final_refine_cryoem_ligand.sh <map>.map <resolution>   # cryo-EM
```

## Usage

### Solver mode selection

qFit-Quantum exposes a single `--mode` flag to choose the conformer-selection backend:

| `--mode` | Final selection step | Backend | Description |
|---|---|---|---|
| `classical` **(default)** | MIQP | CVXPY + SCIP | Original qfit-3.0 behaviour (integer programming) |
| `quantum` | QUBO | D-Wave LeapHybridSampler | qfit-quantum QUBO annealing |

Both modes share all preceding steps (conformer generation, continuous QP scoring, spatial refinement). Only the final discrete occupancy selection differs.

```bash
# Classical mode — identical to qfit-3.0 MIQP (default)
qfit_ligand map.mtz structure.pdb A,1001 -sm 'SMILES' --mode classical

# Quantum mode — QUBO via D-Wave LeapHybridSampler
qfit_ligand map.mtz structure.pdb A,1001 -sm 'SMILES' --mode quantum

# Omitting --mode defaults to classical
qfit_ligand map.mtz structure.pdb A,1001 -sm 'SMILES'
```

Advanced users can override the underlying solver directly:

```bash
--qp-solver CVXPYSolver      # continuous QP backend (Step 3)
--qubo-solver CVXPYSolver    # QUBO backend for --mode quantum
```

### Ligand modeling (X-ray)

To model alternate ligand conformations, first generate a composite omit map excluding bulk solvent:

```bash
phenix.composite_omit_map model.pdb input.mtz omit_type=refine
```

Then run qfit_ligand:

```bash
qfit_ligand [COMPOSITE_OMIT_MAP_FILE] [PDB_FILE] [SELECTION] -sm [SMILES] --mode [classical|quantum]
```

Example (PDB: 7L0K, classical mode):

```bash
qfit_ligand 7L0K_composite_omit_map.mtz \
  example/qfit_ligand_example/7L0K.pdb A,1001 \
  -sm 'Cc1c(c[nH]c1C(=O)N[C@H](C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
  -nc 7000 --mode classical
```

Example (PDB: 7L0K, quantum mode):

```bash
qfit_ligand 7L0K_composite_omit_map.mtz \
  example/qfit_ligand_example/7L0K.pdb A,1001 \
  -sm 'Cc1c(c[nH]c1C(=O)N[C@H](C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
  -nc 7000 --mode quantum
```

The structure-factor file for 7L0K can be downloaded from RCSB; see [`example/README.md`](example/README.md) for the full step-by-step instructions, including how to generate the composite omit map.

### Ligand modeling (cryo-EM)

For cryo-EM maps, use the `-em_lig` flag to reduce overfitting risk. Resolution must also be provided:

```bash
qfit_ligand [MAP_FILE] [PDB_FILE] [SELECTION] -sm [SMILES] -r [RESOLUTION] -em_lig --mode quantum
```

Example (PDB: 8P78, map: EMD-17521):

```bash
qfit_ligand emd_17521.map \
  example/qfit_cryoem_example/8P78.pdb J,401 \
  -sm 'CCc1cnn2c1nc(cc2NCc3ccc[n+](c3)O)N4CCCC[C@H]4CCO' -r 1.9 -em_lig --mode quantum
```

The cryo-EM map can be downloaded from [EMDB (EMD-17521)](https://www.ebi.ac.uk/emdb/EMD-17521).

After running, perform a final refinement:

```bash
qfit_final_refine_cryoem_ligand.sh emd_17521.map 1.9
```

More options and examples are in the [`example/`](example/) directory.

## License

The code is licensed under the MIT license (see `LICENSE`).

Several modules were originally taken from the `pymmlib` package, licensed under the Artistic License 2.0. See the `licenses/` directory for details.


### Recovering final ligand selection and refinement

Quantum-mode `qfit_ligand` writes `selection_checkpoint/` in its output directory
before the final solver submission. It stores lossless candidate coordinates,
B-factors, densities, the input/options/code identity, each exact BQM, and each
resolved response. Keep the entire directory and the original input files.
Response files are published atomically before selection/output continues.

To resume, repeat the original `qfit_ligand` arguments, adding
`--resume-checkpoint /absolute/path/to/selection_checkpoint -d /new/output/path`.
The output directory must not already exist. Resume restores the saved candidates
and uses only saved responses: it never creates a D-Wave sampler, regenerates
candidates, or falls back to another solver. Missing responses, altered inputs,
changed code/options, or mismatched BQMs stop the run. A failure before any response
was durably saved preserves the candidates but cannot finish selection offline.
Historical runs without a candidate checkpoint cannot be repaired from a bitstring
alone. This recovery path targets the final ligand selection stage, not earlier
candidate generation. Keep the same software environment for replay.

Once the qFit PDBs exist, refinement can be started/retried independently:

```bash
python scripts/post/resume_ligand_refinement.py \
  --source /absolute/path/to/qfit-output \
  --reflections /absolute/path/to/observations.mtz \
  --output /absolute/path/to/refinement-recovery \
  --phenix-env /absolute/path/to/phenix_env.sh
```

Use the qFit environment on `PATH`. Rerun this same command after a failure.
The runner preserves immutable input copies and failed attempt directories, then
restarts the Phenix refinement stage in a fresh attempt. It does not continue an
individual Phenix macrocycle. A successful run is checksum-verified and returned
without another refinement. A lock prevents concurrent attempts in one output
root. `--timeout-seconds` terminates the attempt's process group and records a
failure. No selection solver is invoked by this runner. Inputs, script or environment
setup changes require a new output root. Refinement still requires a working
Phenix installation and the original reflection/free-flag data.
