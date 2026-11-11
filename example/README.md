# Example data and usage scenarios

This directory contains representative ligand cases used to demonstrate `qfit_ligand`,
the ligand multiconformer modeling workflow of qFit-Quantum. Each example reuses the
standard pipeline described in the [root README](../README.md); they differ only in the
type of input map (X-ray composite omit map vs. cryo-EM map).

These three cases demonstrate input preparation and CLI usage. They are not the
representative contact-analysis figures in the current manuscript. The deposited
PDB coordinates are included in this repository;
precomputed X-ray MTZ maps are included, while the cryo-EM map is downloaded
from EMDB as noted below.

> **Scope.** This repository is intentionally limited to ligand multiconformer modeling.
> Full-protein modeling with `qfit_protein` is outside the scope of this repository and
> is not demonstrated here. For protein-level examples, see the original
> [qFit-3.0 repository](https://github.com/ExcitedStates/qfit-3.0).

## Summary of provided examples

| Case  | Method  | PDB file                          | Ligand | Chain | Residue | Notes                                  |
|-------|---------|-----------------------------------|--------|-------|---------|----------------------------------------|
| 7L0K  | X-ray   | `qfit_ligand_example/7L0K.pdb`    | XE7    | A     | 1001    | X-ray CLI example                          |
| 2VWX  | X-ray   | `qfit_ligand_example/2VWX.pdb`    | 7X4    | A     | 1889    | X-ray CLI example                          |
| 8P78  | Cryo-EM | `qfit_cryoem_example/8P78.pdb`    | 1QK    | J     | 401     | CLI example; map EMD-17521            |

For each case, you will need:
- The deposited PDB file (included in this repository).
- The included X-ray map or a map generated from the RCSB structure factors;
  download the cryo-EM map from EMDB.
- The ligand SMILES (provided below).

Run each method in a separate output directory. Independent CLI runs can generate
different stochastic candidate pools; the paired benchmark instead reuses saved
candidate arrays. These examples demonstrate input preparation and mode selection,
not automatic reconstruction of the paired benchmark. Evaluate the three final
models together with [evaluate_ligand_models.py](../scripts/post/README.md).

## 1. X-ray example — 7L0K

PDB 7L0K provides an X-ray ligand modeling example. The commands below demonstrate
the CLI; the selected ensemble depends on the actual inputs and saved candidate pool.

**Step 1. Download the structure factor file from RCSB:**

```bash
cd example/qfit_ligand_example
curl -O https://files.rcsb.org/download/7L0K-sf.cif
phenix.cif_as_mtz 7L0K-sf.cif --extend_flags
```

**Step 2. Generate a composite omit map.** The composite omit map is the recommended
input for X-ray ligand modeling because it reduces model bias:

```bash
phenix.composite_omit_map 7L0K.pdb 7L0K-sf.mtz omit_type=refine
mv composite_omit_map.mtz 7L0K_composite_omit_map.mtz
```

> **Note.** A pre-computed `7L0K_composite_omit_map.mtz` is already provided in this directory, so you can skip the omit-map step if you only want to run `qfit_ligand`.

**Step 3. Run `qfit_ligand`:**

Use `--mode quantum` (QUBO, qFit-Quantum) or `--mode classical` (MIQP, qFit-3.0 behaviour):

```bash
# QUBO mode — qFit-Quantum (requires D-Wave credentials)
qfit_ligand 7L0K_composite_omit_map.mtz 7L0K.pdb A,1001 \
    -sm 'Cc1c(c[nH]c1C(=O)N[C@H](C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
    -nc 7000 --mode quantum

# Classical MIQP mode — identical to qFit-3.0 (no D-Wave required)
qfit_ligand 7L0K_composite_omit_map.mtz 7L0K.pdb A,1001 \
    -sm 'Cc1c(c[nH]c1C(=O)N[C@H](C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
    -nc 7000 --mode classical
```

The main output is `multiconformer_ligand_bound_with_protein.pdb`.

**Step 4. Refine the result:**

```bash
qfit_final_refine_ligand.sh 7L0K-sf.mtz
```

## 2. X-ray example — 2VWX

PDB 2VWX provides a second X-ray ligand modeling example.

```bash
cd example/qfit_ligand_example
curl -O https://files.rcsb.org/download/2VWX-sf.cif
phenix.cif_as_mtz 2VWX-sf.cif --extend_flags

phenix.composite_omit_map 2VWX.pdb 2VWX-sf.mtz omit_type=refine
mv composite_omit_map.mtz 2VWX_composite_omit_map.mtz

# QUBO mode — qFit-Quantum
qfit_ligand 2VWX_composite_omit_map.mtz 2VWX.pdb A,1889 \
    -sm 'c1cc(cc(c1)S(=O)(=O)N)Nc2nccc(n2)Nc3c(ccc4c3OCO4)Cl' \
    -nc 7000 --mode quantum

# Classical MIQP mode — qFit-3.0 behaviour
# qfit_ligand 2VWX_composite_omit_map.mtz 2VWX.pdb A,1889 \
#     -sm 'c1cc(cc(c1)S(=O)(=O)N)Nc2nccc(n2)Nc3c(ccc4c3OCO4)Cl' \
#     -nc 7000 --mode classical

qfit_final_refine_ligand.sh 2VWX-sf.mtz
```

## 3. Cryo-EM example — 8P78

PDB 8P78 is the cryo-EM case study, in which the inhibitor dinaciclib (ligand code 1QK)
is bound to the CDK-activating kinase (CAK). The reported resolution is 1.9 Å.

**Step 1. Download the cryo-EM map (EMD-17521) from EMDB:**

```bash
cd example/qfit_cryoem_example
curl -O https://files.wwpdb.org/pub/emdb/structures/EMD-17521/map/emd_17521.map.gz
gunzip emd_17521.map.gz
```

**Step 2. Run `qfit_ligand` with the `-em` flag and an explicit resolution.**
The `-em` flag selects electron scattering. The revised benchmark keeps Kmax=3:

```bash
# QUBO mode — qFit-Quantum
qfit_ligand emd_17521.map 8P78.pdb \
    -r 1.9 J,401 \
    -sm 'CCc1cnn2c1nc(cc2NCc3ccc[n+](c3)O)N4CCCC[C@H]4CCO' \
    -em --mode quantum

# Classical MIQP mode — qFit-3.0 behaviour
# qfit_ligand emd_17521.map 8P78.pdb \
#     -r 1.9 J,401 \
#     -sm 'CCc1cnn2c1nc(cc2NCc3ccc[n+](c3)O)N4CCCC[C@H]4CCO' \
#     -em --mode classical
```

**Step 3. Refine the result for cryo-EM:**

```bash
qfit_final_refine_cryoem_ligand.sh emd_17521.map 1.9
```

## Common options

A few `qfit_ligand` flags appear in multiple examples above:

- `--mode classical` — use the original qFit-3.0 MIQP solver (CVXPY + SCIP). No D-Wave
  credentials required. This is the **default**.
- `--mode quantum` — use the qFit-Quantum QUBO solver (D-Wave LeapHybridSampler).
  Requires a [D-Wave Leap](https://cloud.dwavesys.com/leap/) account and `dwave config create`.
- `-l 2FOFCWT,PH2FOFCWT` — map column labels for X-ray MTZ files (composite omit map).
- `-r <resolution>` — explicit resolution in Å. Required for cryo-EM maps; optional
  for X-ray (read from the MTZ header by default).
- `-sm '<SMILES>'` — ligand SMILES with explicit stereochemistry where deposited.
- `-nc <N>` — number of sampled ligand conformers (default 5,000 for ligands with
  at most 25 ligand atoms, 7,000 otherwise).
- `-em` — electron scattering for cryo-EM maps.
- `-em_lig` — separate preset reducing Kmax to 2.
- `--mode quantum --qubo-solver SASolver` — CPU SA, seed 1729, 128 reads, 2000 sweeps.
- `-p <N>` — number of parallel threads (for example, `-p 4`).

For the full option list, run `qfit_ligand --help`.

## Output

For all three examples, the primary output is `multiconformer_ligand_bound_with_protein.pdb`,
which contains the selected ligand conformers with refined occupancies. The final
refinement step produces the corresponding reciprocal-space (X-ray) or real-space
(cryo-EM) refined outputs for the supplied inputs. Reproducing archived benchmark models
requires their run-specific inputs, settings and candidate checkpoints.
