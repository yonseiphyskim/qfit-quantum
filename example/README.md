# Example data and usage scenarios

These three cases demonstrate the [`qfit_ligand` workflow](../README.md) using
the starting PDBs, SMILES and sampling settings recorded in the benchmark.
The two X-ray composite omit maps are included. For 8P78, download the cryo-EM
map from EMDB and compare its uncompressed SHA-256 with the value below.

> **Scope.** This repository is intentionally limited to ligand multiconformer modeling.
> Full-protein modeling with `qfit_protein` is outside the scope of this repository and
> is not demonstrated here. For protein-level examples, see the original
> [qFit-3.0 repository](https://github.com/ExcitedStates/qfit-3.0).

## Summary of provided examples

| Case | Modality | Ligand site | Requested conformers (`-nc`) | Benchmark selection map SHA-256 |
|---|---|---|---:|---|
| 7L0K | X-ray | XE7 A,1001 | 10,000 | `3a5447a662c7ec07919a6791a5070e48509b02181656234b4fe5af9d5292a951` |
| 2VWX | X-ray | 7X4 A,1889 | 10,000 | `9968d90e77dec70d0c909ab4508389bc760570bec0861660eb438ed1b9d0c12e` |
| 8P78 | cryo-EM | 1QK J,401 | 5,000 | `852cee319e0051a0cf018330263ac2322c52c65f9bf03d6cce5080b176fa1ce6` |

`-nc` sets the number requested during conformer generation. The paper's
`N` counts candidates entering discrete selection after filtering.
Independent CLI runs sample new candidate pools. The paper's paired comparisons
start all three methods from the same saved candidate checkpoint for each entry.
Use the reproduction package for those selections. Evaluate the three final
models together with [evaluate_ligand_models.py](../scripts/post/README.md).

## 1. X-ray example — 7L0K

**Step 1. Prepare the observed structure factors for final refinement.**
Use the included `7L0K_composite_omit_map.mtz` for conformer selection.

```bash
cd example/qfit_ligand_example
curl -O https://files.rcsb.org/download/7L0K-sf.cif
phenix.cif_as_mtz 7L0K-sf.cif --extend_flags
```

**Step 2. Run `qfit_ligand`.**

Use `--mode quantum` (QUBO, qFit-Quantum) or `--mode classical` (MIQP, qFit-3.0 behaviour):

```bash
# QUBO mode — qFit-Quantum (requires D-Wave credentials)
qfit_ligand 7L0K_composite_omit_map.mtz 7L0K.pdb A,1001 \
    -sm 'Cc1c(c[nH]c1C(=O)NC(C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
    -nc 10000 -p 8 --mode quantum -d 7L0K-hybrid

# Classical MIQP mode — identical to qFit-3.0 (no D-Wave required)
qfit_ligand 7L0K_composite_omit_map.mtz 7L0K.pdb A,1001 \
    -sm 'Cc1c(c[nH]c1C(=O)NC(C)c2cc([nH]n2)C(=O)N)Cc3ccc(nc3)C(F)(F)F' \
    -nc 10000 -p 8 --mode classical -d 7L0K-miqp
```

Each method writes `multiconformer_ligand_bound_with_protein.pdb` in its output directory.

**Step 3. Refine each result in its output directory.**

```bash
for run in 7L0K-hybrid 7L0K-miqp; do
    cp 7L0K-sf.mtz "$run/"
    (cd "$run" && qfit_final_refine_ligand.sh 7L0K-sf.mtz)
done
```

## 2. X-ray example — 2VWX

PDB 2VWX provides a second X-ray ligand modeling example.

```bash
cd example/qfit_ligand_example
curl -O https://files.rcsb.org/download/2VWX-sf.cif
phenix.cif_as_mtz 2VWX-sf.cif --extend_flags

# QUBO mode — qFit-Quantum
qfit_ligand 2VWX_composite_omit_map.mtz 2VWX.pdb A,1889 \
    -sm 'c1cc(cc(c1)S(=O)(=O)N)Nc2nccc(n2)Nc3c(ccc4c3OCO4)Cl' \
    -nc 10000 -p 2 --mode quantum -d 2VWX-hybrid

# Classical MIQP mode — qFit-3.0 behaviour
# qfit_ligand 2VWX_composite_omit_map.mtz 2VWX.pdb A,1889 \
#     -sm 'c1cc(cc(c1)S(=O)(=O)N)Nc2nccc(n2)Nc3c(ccc4c3OCO4)Cl' \
#     -nc 10000 -p 2 --mode classical -d 2VWX-miqp

cp 2VWX-sf.mtz 2VWX-hybrid/
(cd 2VWX-hybrid && qfit_final_refine_ligand.sh 2VWX-sf.mtz)
```

## 3. Cryo-EM example — 8P78

PDB 8P78 is the cryo-EM case study, in which the inhibitor dinaciclib (ligand code 1QK)
is bound to the CDK-activating kinase (CAK). The reported resolution is 1.9 Å.

**Step 1. Download the cryo-EM map (EMD-17521) from EMDB:**

```bash
cd example/qfit_cryoem_example
curl -fLO https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-17521/map/emd_17521.map.gz
gunzip emd_17521.map.gz
shasum -a 256 emd_17521.map
```

**Step 2. Run `qfit_ligand` with the `-em` flag and an explicit resolution.**
The `-em` flag selects electron scattering. The revised benchmark keeps Kmax=3:

```bash
# QUBO mode — qFit-Quantum
qfit_ligand emd_17521.map 8P78.pdb \
    -r 1.9 J,401 \
    -sm 'CCc1cnn2c1nc(cc2NCc3ccc[n+](c3)O)N4CCCC[C@H]4CCO' \
    -nc 5000 -p 1 -em --mode quantum -d 8P78-hybrid

# Classical MIQP mode — qFit-3.0 behaviour
# qfit_ligand emd_17521.map 8P78.pdb \
#     -r 1.9 J,401 \
#     -sm 'CCc1cnn2c1nc(cc2NCc3ccc[n+](c3)O)N4CCCC[C@H]4CCO' \
#     -nc 5000 -p 1 -em --mode classical -d 8P78-miqp
```

**Step 3. Refine the result for cryo-EM:**

```bash
(cd 8P78-hybrid && qfit_final_refine_cryoem_ligand.sh ../emd_17521.map 1.9)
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
- `-sm '<SMILES>'` — the ligand SMILES recorded in the selection checkpoint.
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
