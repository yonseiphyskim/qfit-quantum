# Example data and usage scenarios

This directory contains the input files used to demonstrate qFit-Quantum on representative ligand cases. Each example reuses the standard `qfit_ligand` workflow described in the [root README](../README.md); the variations below differ only in the type of input map (composite omit, event, cryo-EM).

> **Scope.** This repository is intentionally limited to ligand multiconformer modeling. Full-protein modeling with `qfit_protein` is outside the scope of this repository and is not demonstrated here. For protein-level examples, see the original [qFit-3.0 repository](https://github.com/ExcitedStates/qfit-3.0).

## 1. Ligand on a composite omit map (X-ray)

The composite omit map is the recommended input for X-ray ligand modeling because it reduces model bias. To generate one, run without bulk-solvent correction:

```bash
phenix.composite_omit_map input.mtz model.pdb omit-type=refine exclude_bulk_solvent=True
```

Then run `qfit_ligand` with the appropriate selection. The number of sampled ligand conformers can be controlled with `-nc` (defaults: 5,000 for ligands with fewer than 25 heavy atoms, 7,000 otherwise). The `-p` flag enables parallel execution.

Example (PDB: 4MS6):

```bash
qfit_ligand qfit_ligand_example/4ms6_composit_map.mtz \
  qfit_ligand_example/4ms6.pdb \
  -l 2FOFCWT,PH2FOFCWT A,702 \
  -sm 'C1C[C@H](NC1)C(=O)CCC(=O)N2CCC[C@H]2C(=O)O' -nc 7000
```

The main output is `multiconformer_ligand_bound_with_protein.pdb`. To refine it:

```bash
qfit_final_refine_ligand.sh 4ms6.mtz
```

## 2. Ligand on an event map

For event maps (e.g., from PanDDA), the map labels differ and resolution must be specified:

```bash
qfit_ligand qfit_ligand_example/x3200_event_map.native.ccp4 \
  qfit_ligand_example/singl_conf_x3200_pandda_model.pdb \
  -l FWT,PHWT -r 1.05 A,201 \
  -sm 'O=C1CCCN1NC2=NC=NC=C2C3=C(F)C=CC=N3'
```

## 3. Ligand on a cryo-EM map

Use `-em_lig` to reduce overfitting risk, and specify the resolution:

```bash
qfit_ligand EMD-17513.map qfit_cryoem_example/8P70.pdb \
  -r 2.0 A,201 \
  -sm 'O=C1CCCN1NC2=NC=NC=C2C3=C(F)C=CC=N3' -em_lig
```

The cryo-EM map can be downloaded from [EMDB (EMD-17513)](https://www.ebi.ac.uk/emdb/EMD-17513). To refine the output:

```bash
qfit_final_refine_cryoem_ligand.sh EMD-17513.map 2.0
```
