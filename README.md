# qFit-Quantum

[![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)

**qFit-Quantum** implements **Quantum-qFit**, the ligand conformer selection
method described in the [manuscript](#manuscript-scope). It extends
[qFit](https://github.com/ExcitedStates/qfit-3.0) to study how the choice of
ligand conformers and their occupancies affects modeled protein–ligand contacts.

The software supports three ways to select conformers from X-ray or cryo-EM
density maps. The classical workflow uses mixed-integer quadratic programming
(MIQP). Quantum-qFit uses a quadratic unconstrained binary optimization (QUBO)
formulation with either CPU simulated annealing or D-Wave's hybrid service.

## What's Different from qFit-3.0

The original qFit-3.0 solves the conformer-selection problem with a two-stage **QP → MIQP** pipeline. The MIQP uses hard constraints (total occupancy ≤ 1, minimum occupancy, cardinality limit) and is NP-hard, with computational cost depending on candidate count and instance difficulty.

qFit-Quantum replaces only the final discrete-selection stage with a **QP → QUBO** pipeline:

1. **QUBO formulation.** Continuous occupancy weights are discretized via unary encoding (`w_i = Δ · Σ_k y_ik` with `K = 10` and `Δ = 0.1`). The MIQP inequality constraints (total occupancy ≤ 1, upper/lower occupancy bounds, cardinality) are converted to equality constraints with non-negative slack variables and incorporated into the objective as quadratic penalty terms (λ₁–λ₄ = 100). The resulting QUBO matrix is symmetrized via `Q ← (Q + Qᵀ)/2`.

2. **Hybrid quantum–classical optimization.** The QP stage is solved classically with [CVXPY](https://www.cvxpy.org); only the final discrete selection is delegated to D-Wave's [LeapHybridSampler](https://docs.dwavesys.com/docs/latest/c_solver_parameters.html), which combines classical decomposition with quantum-annealing subroutines.

3. **Paired benchmark.** The revised comparison uses shared candidate pools for classical MIQP, D-Wave hybrid QUBO and single-seed CPU SA. The QUBO uses an integer cardinality slack, giving `31N+10+Kmax` variables. Counts at or below `Kmax` can incur zero cardinality penalty; higher counts remain possible when the data term outweighs the finite penalty. See [the formulation](docs/qubo_formulation.md).

Key code changes are localized to `src/qfit/solvers.py` (QUBO coefficient assembly, D-Wave integration, MIQP port from qfit-3.0) and `src/qfit/qfit.py` (solver dispatch and BIC loop). The `--mode` and `--qubo-solver` options select MIQP, hybrid QUBO or CPU SA (see [Usage](#usage)).

Implementation details for map scaling, QUBO coefficient construction, penalty weights, unary encoding, and slack bit-widths are documented in [docs/qubo_formulation.md](docs/qubo_formulation.md).

> **Scope.** This repository is intentionally limited to **ligand** multiconformer modeling (X-ray and cryo-EM). Full-protein modeling with `qfit_protein` is outside the scope of this repository: it is not part of the ligand benchmark described here. For protein-level multiconformer modeling, see the original [qFit-3.0 repository](https://github.com/ExcitedStates/qfit-3.0).

## Manuscript scope

The current manuscript is **QUBO-based ligand conformer selection for protein–ligand contact interpretation**.
It compares MIQP (qFit-ligand) with SA-QUBO and Hybrid-QUBO
(Quantum-qFit) on 135 X-ray entries and a separate 15-entry cryo-EM series,
with shared candidate pools. Matching archived candidate hashes are documented
in the companion data package; the original serialized candidate checkpoints
are not distributed with these archives.
Both modalities use Kmax=3, a 0.2 selection threshold and ligand BIC disabled.
MIQP imposes the selection limits as hard constraints. QUBO uses finite penalties,
so its final positive-occupancy ensemble can exceed three conformers.
RSCC uses one three-model union mask per entry.

Figure 3 shows the geometry-based contact screen across all 135 X-ray entries.
Figure 4 examines the 4YQ9 TrmD complex using the Protein–Ligand Interaction
Profiler (PLIP). Sections S5 and S9 of the Supporting Information describe
the two analyses and the accompanying data archive, `Quantum_qFit_Data_20261222_v2.zip`.
That archive contains the 450 final models, run records, paired statistics,
geometry-screen code and feature tables, original PLIP XML reports for the
four representative entries, and scripts to prepare PLIP inputs, invoke an
externally installed PLIP, and rebuild the archived analysis tables.
See its README for exact commands and reproduction limits.

This source package was prepared from the supplied 2026-12-21 source archive
(identifier `700ca34`).

Use both ZIPs together. The supplied benchmark records do not include the
original candidate-density arrays, serialized BQMs, or all input maps and
refinement inputs; an exact offline replay of all 150 benchmark entries is
therefore outside the distributed package's scope.

The [CLI examples](example/README.md) use the benchmark input structures and
case-specific sampling settings.
For benchmark Hybrid request timing, see [the reproduction guide](docs/reproducibility.md#hybrid-request-time-policy).

## Citation

If you use qFit-Quantum, please cite the original preprint.

> Jiyun Lee, Haeseong Kim, Junho Lee, Joonsuk Huh  
> [arXiv:2610.29058](https://arxiv.org/abs/2610.29058) (2026)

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

### 1. Install from the code ZIP or GitHub

If you have the code ZIP, extract it and open a terminal in the folder
containing `environment.yml`. To get the source from GitHub, run

```bash
git clone https://github.com/yonseiphyskim/qfit-quantum.git
cd qfit-quantum
```

From the source folder, create the environment and install qFit-Quantum.

```bash
mamba env create -f environment.yml
mamba activate qfit-quantum
pip install .
```

### 2. Configure D-Wave access

A [D-Wave Leap](https://cloud.dwavesys.com/leap/) account is required only for the hybrid QUBO backend. Classical MIQP and CPU SA do not require cloud credentials. After creating an account, configure your API token:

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
- [dimod](https://docs.ocean.dwavesys.com/en/stable/docs_dimod/), [dwave-system](https://docs.ocean.dwavesys.com/en/stable/docs_system/sdk_index.html), `dwave-samplers`
- RDKit, CCTBX, PySCIPOpt/SCIP and the remaining dependencies in `environment.yml`
- For strain only: the additional dependencies in `scripts/strain/requirements.txt`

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

Use `--mode` to choose MIQP or QUBO and `--qubo-solver` to select the QUBO sampler:

| `--mode` | Final selection step | Backend | Description |
|---|---|---|---|
| `classical` **(default)** | MIQP | CVXPY + SCIP | Uses ECOS_BB as a fallback if SCIP is unavailable or fails |
| `quantum` | QUBO | D-Wave LeapHybridSampler | Hybrid QUBO annealing |
| `quantum` with `--qubo-solver SASolver` | QUBO | D-Wave CPU SimulatedAnnealingSampler | Seed 1729, 128 reads, 2000 sweeps |

All 150 benchmark MIQP runs used SCIP. To verify the backend for a new run,
look for `MIQP solved with SCIP (status: optimal)` in `qfit_ligand.log`.
The three workflows share conformer generation, continuous QP scoring and
spatial refinement. The benchmark reused the same saved candidate arrays
for each method. Independent CLI runs can sample different candidate pools.

```bash
# Classical mode — qFit-3.0 MIQP formulation (default)
qfit_ligand map.mtz structure.pdb A,1001 -sm 'SMILES' --mode classical

# Quantum mode — QUBO via D-Wave LeapHybridSampler
qfit_ligand map.mtz structure.pdb A,1001 -sm 'SMILES' --mode quantum

# Omitting --mode defaults to classical
qfit_ligand map.mtz structure.pdb A,1001 -sm 'SMILES'
```

Quantum-mode users can select the underlying solvers below. Classical mode
selects the default QP solver and CVXPYSolver for MIQP:

```bash
--qp-solver CVXPYSolver      # continuous QP backend (Step 3)
--qubo-solver CVXPYSolver    # hybrid QUBO backend for --mode quantum
--qubo-solver SASolver       # CPU SA backend for --mode quantum
```

### Ligand modeling (X-ray)

To model alternate ligand conformations, first generate a composite omit map:

```bash
phenix.composite_omit_map model.pdb input.mtz omit_type=refine
```

Then run qfit_ligand:

```bash
qfit_ligand [COMPOSITE_OMIT_MAP_FILE] [PDB_FILE] [SELECTION] -sm [SMILES] --mode [classical|quantum]
```

Example (PDB: 7L0K, classical mode):

```bash
qfit_ligand example/qfit_ligand_example/7L0K_composite_omit_map.mtz \
  example/qfit_ligand_example/7L0K.pdb A,1001 \
  -sm 'Cc1c(c[nH]c1C(=O)NC(C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
  -nc 10000 -p 8 --mode classical -d 7L0K-miqp
```

Example (PDB: 7L0K, quantum mode):

```bash
qfit_ligand example/qfit_ligand_example/7L0K_composite_omit_map.mtz \
  example/qfit_ligand_example/7L0K.pdb A,1001 \
  -sm 'Cc1c(c[nH]c1C(=O)NC(C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
  -nc 10000 -p 8 --mode quantum -d 7L0K-hybrid
```

The included 7L0K composite omit map is the benchmark selection input.
The [example instructions](example/README.md) also cover obtaining the
observed structure factors for refinement.

### Ligand modeling (cryo-EM)

For cryo-EM maps, use `-em` for electron scattering and provide the map resolution. The revised runs retain Kmax=3. The separate `-em_lig` preset lowers Kmax to 2 and is not the revised benchmark setting:

```bash
qfit_ligand [MAP_FILE] [PDB_FILE] [SELECTION] -sm [SMILES] -r [RESOLUTION] -em --mode quantum
```

Example (PDB: 8P78, map: EMD-17521):

```bash
qfit_ligand emd_17521.map \
  example/qfit_cryoem_example/8P78.pdb J,401 \
  -sm 'CCc1cnn2c1nc(cc2NCc3ccc[n+](c3)O)N4CCCC[C@H]4CCO' -nc 5000 -p 1 -r 1.9 -em --mode quantum
```

The cryo-EM map can be downloaded from [EMDB (EMD-17521)](https://www.ebi.ac.uk/emdb/EMD-17521).

After running, perform a final refinement:

```bash
qfit_final_refine_cryoem_ligand.sh emd_17521.map 1.9
```

For a local SA run with the same QUBO, use `--mode quantum --qubo-solver SASolver`.
This performs one seeded call: seed 1729, 128 reads, 2000 sweeps.

The cryo-EM refinement wrapper performs five cycles with automatic weight search,
electron scattering, and the archived qFit residue cull at occupancy `<0.09`.
A bounded recovery restarts divergent automatic searches from unchanged coordinates;
it does not fix the refinement weight. PDB precision excess is repaired in 0.01 steps.
To use verified ligand dictionaries, pass them after the resolution:

```bash
qfit_final_refine_cryoem_ligand.sh map.map 1.9 verified_ligand.cif other_residues.cif
```

Use the same dictionaries for all three methods. The corrected 8P6Y run uses
GeoStd AGS restraints and preserves its ACE restraints. Supplying these CIFs
bypasses automatic dictionary generation; the wrapper does not replace AGS silently.

Evaluate all three final models together so that every RSCC uses the same union mask:

```bash
python scripts/post/evaluate_ligand_models.py --map map.map --resolution 1.9 --em \
  --selection J,401 --model classical=classical.pdb --model quantum=quantum.pdb \
  --model sa=sa.pdb --edia --output metrics.json
```

`RSCC_common_mask` is the primary score; individual-mask RSCC is also retained.
EDIA uses the final occupancies. For optional `--strain NAME=JSON` inputs,
use the [strain adapter](#torsion-strain-calculation) on each final PDB with
the same `--selection`. The evaluator checks `pdb_sha256` and `selection`
before computing `sum(occupancy * strain)` in TEU without renormalization.

More options and examples are in the [`example/`](example/) directory.

## Torsion strain calculation

A pinned torsion-strain calculation adapter is provided in
[`scripts/strain/`](scripts/strain/). The companion data archive preserves the
reported ensemble-level strain sums for the 450 final models in the 150-entry
benchmark, including the 1,135 positive-occupancy conformers. The source package
pins the engine and torsion library by commit and file hashes. New scoring runs
require the corresponding ligand CCD inputs and the separately retrieved upstream
files. The submission packaging checks did not rerun the strain engine; they
verified the archived aggregate values and paired statistics. Retain the recorded
version and hashes with new calculations.
It uses the original [ChemInfTools strainfilter](https://github.com/docking-org/ChemInfTools/tree/ffe3d0c9df04c7279e290f610135ca5ec8143e3c/apps/strainfilter),
commit `ffe3d0c9df04c7279e290f610135ca5ec8143e3c`, with
`TL_2.1_VERSION_6.xml` (SHA-256 `5920cdbeab5967efac916e2c66b16e72532810eb525fa41c67d84ad4af642a09`).
The installer retrieves the original files without modification and verifies every
file against the recorded hashes; it does not fetch a moving branch.

```bash
python -m pip install -r scripts/strain/requirements.txt
python scripts/strain/upstream.py --directory /path/to/strainfilter
python scripts/strain/calculate_strain.py \
  --pdb final.pdb --selection A,1001 --ccd ligand_component.cif \
  --upstream /path/to/strainfilter --output /new/path/strain-result
```

Provide the matching [RCSB Chemical Component Dictionary](https://www.wwpdb.org/data/ccd)
CIF for the ligand; the output records its checksum. Each positive-occupancy
conformer is scored separately using its final PDB coordinates and CCD bonds/formal
charges. The converter adds no explicit hydrogens and performs no geometry
optimization. The original `strainfilter` lookup is used, not its `noh` variant.
The primary score is `sum(final occupancy * conformer strain)` in **TEU**, without
occupancy renormalization or a minimum-over-conformers substitution. Invalid upstream
scores or absent matched torsions are flagged. TEU is a torsion-population score;
it is not a force-field total strain energy or a conversion to kcal/mol.

The output includes per-conformer MOL2 files, torsion details, coordinate-preservation
checks and `strain.json`. Pass that JSON to `evaluate_ligand_models.py` as
`--strain classical=...`, `--strain quantum=...` and `--strain sa=...`.
For the audited 4ZBL/4M9 fragment, `--allow-4m9-oxt` permits only the missing CCD
leaving atom OXT; it does not generate atoms or include cross-residue covalent-link
torsions. Existing output directories are never overwritten.

### About / Authorship: Torsion Library

The [original library preamble](https://github.com/docking-org/ChemInfTools/blob/ffe3d0c9df04c7279e290f610135ca5ec8143e3c/apps/strainfilter/TL_2.1_VERSION_6.xml#L9-L30)
asks software integrating or distributing it to print the following text in the
About/Authorship section or at startup. This statement is reproduced verbatim and
is also printed by our strain command:

> This software uses the Torsion Library jointly developed by the University of Hamburg, Center for Bioinformatics, Hamburg, Germany and F. Hoffmann-La-Roche Ltd., Basel, Switzerland.

The preamble also states: “In scientific literature or written documentation, cite
at least one of the following publications:” Its two listed references are:

1. Schärfer, C., Schulz-Gasch, T., Ehrlich, H.C., Guba, W., Rarey, M., Stahl, M. (2013). Torsion Angle Preferences in Drug-like Chemical Space: A Comprehensive Guide. Journal of Medicinal Chemistry, 56 (6):2016-28. [DOI](https://doi.org/10.1021/jm3016816).
2. Guba, W., Meyder, A., Rarey, M., and Hert, J. (2015). Torsion Library Reloaded: A New Version of Expert-Derived SMARTS Rules for Assessing Conformations of Small Molecules. Journal of Chemical Information and Modeling, DOI: acs.jcim.5b00522. [DOI](https://doi.org/10.1021/acs.jcim.5b00522).

For the strain-scoring method, also cite Gu, S.; Smith, M. S.; Yang, Y.; Irwin, J. J.;
Shoichet, B. K. **Ligand Strain Energy in Large Library Docking.** *J. Chem. Inf.
Model.* **2021**, *61*, 4331–4341. [DOI](https://doi.org/10.1021/acs.jcim.1c00368).
This additional method citation is distinct from the library's required attribution.

The upstream XML grants use subject to its attribution text and provides no warranty.
No standalone software LICENSE/COPYING file was found at the pinned ChemInfTools
revision. Its source and library are therefore retrieved separately and retain their
upstream notices; this repository does not relicense them under its MIT license.

## License

The qFit-Quantum code is licensed under the MIT license (see `LICENSE`).
The separately retrieved strainfilter dependency retains its upstream notices;
see [the original Torsion Library preamble](licenses/torsion-library-notice.txt).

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

## Verifying this source archive

From the extracted root, use `sha256sum -c PACKAGE_SHA256SUMS.txt` (or an
equivalent SHA-256 utility) to check the distributed files. The manifest excludes
itself. The submission packaging checks covered Python source syntax and the
NumPy QUBO energy identity; full solver, density-map, refinement, and strain
execution require the environment and external inputs documented above.
