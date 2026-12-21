# Ligand refinement and evaluation

Use the ligand wrappers below for the current X-ray and cryo-EM comparison.
Install qFit and load the separately installed Phenix environment. Run each
method in its own working directory, keeping source models and maps unchanged.
See the [root README](../../README.md) for installation, citations and solver modes.

## Final refinement

```bash
source /path/to/phenix/phenix_env.sh
conda activate qfit-quantum
# In each method's output directory:
qfit_final_refine_ligand.sh observations.mtz
# Cryo-EM, with the same verified dictionaries for all methods:
qfit_final_refine_cryoem_ligand.sh map.map 1.9 ligand.cif other_residues.cif
```

The default inputs are `multiconformer_ligand_bound_with_protein.pdb` and
`multiconformer_ligand_only.pdb`. The X-ray wrapper accepts explicit model/ligand
arguments and an optional `--BDC` value. Observation and free-flag labels are
automatically detected from the MTZ; this wrapper has no explicit label override.
Prepare unambiguous input columns before invoking it.
Record the Phenix version and actual settings. The cryo-EM ligand wrapper uses
five cycles, electron scattering and automatic weight search, followed by the
archived qFit occupancy cull and minimal target-ligand rounding repair.
`real_space_refine_auto.py` and `postprocess_cryoem_ligand.py` implement those steps.
For X-ray retries, use `resume_ligand_refinement.py` as described in the root README.

## Evaluate classical, hybrid and SA together

Use an explicit ligand selection and one common input map. The primary RSCC is
computed on the union of all supplied ligand models. Include all three models in
one call for a three-method comparison; do not combine scores from separate pairs.

```bash
evaluate_ligand_models.py \
  --map common_map.mtz --label 2FOFCWT,PH2FOFCWT --resolution 1.9 \
  --selection A,1001 \
  --model classical=classical_final.pdb \
  --model quantum=quantum_final.pdb \
  --model sa=sa_final.pdb \
  --edia --output metrics.json
```

For cryo-EM use the corresponding map file and add `--em`. If running from a
checkout instead of an installed script, prefix the command with
`python scripts/post/`. The output records `RSCC_common_mask` (primary),
`RSCC_individual_mask` (auxiliary), atom counts, alternate labels, input hashes and
optional EDIA values. Use the final occupancy-weighted EDIAm; weights are not
renormalized. Existing output JSON files are refused.

Calculate strain with the [pinned strain adapter](../strain/README.md), then add:

```bash
--strain classical=classical_strain/strain.json \
--strain quantum=quantum_strain/strain.json \
--strain sa=sa_strain/strain.json
```

Both evaluation commands check each strain JSON against the original PDB's
`pdb_sha256` and the exact `--selection` string. This also applies when using
`--ignore-anisou`. If either field is missing or differs, regenerate the JSON
from the matching final PDB. Moving a file leaves its checksum unchanged.
All models must use the same `method`, `library_version` and `unit`. The primary strain
is the sum of final occupancy times conformer strain, in TEU. A two-method study
may use the same models CLI with two `--model` arguments; the resulting union mask
then belongs to that two-model comparison. `evaluate_ligand_pair.py` remains the
shared implementation and a two-model convenience CLI.

## Multiple cases

Prepare one TSV row per case: case ID, selection, resolution, common map,
classical PDB, quantum PDB, SA PDB. Use absolute input paths and no header.
For an X-ray batch, replace the old protein-wide comparison loop with:

```bash
set -e
mkdir -p metrics
while IFS="$(printf '\t')" read -r case_id selection resolution map classical quantum sa; do
  [ -n "$case_id" ] || continue
  evaluate_ligand_models.py --map "$map" --resolution "$resolution" \
    --selection "$selection" --model "classical=$classical" \
    --model "quantum=$quantum" --model "sa=$sa" --edia \
    --output "metrics/${case_id}.json"
done < cases.tsv
```

Use distinct case IDs. Add `--em` for a cryo-EM batch. Map labels default to
`2FOFCWT,PH2FOFCWT`; supply the actual labels for other MTZ files. The loop stops
on a failed case and refuses existing outputs; to continue, provide a TSV of
remaining cases. It invokes evaluation only, not selection or refinement.

## Split final ligand conformers

```bash
split_multiconformer_ligand.py final.pdb --residue A,1001 \
  --output_name final -d conformers
```

A conformer file includes its alternate atoms plus shared atoms. Altloc labels
are cleared, while coordinates, original atom occupancies, B factors and matching
ANISOU records are retained. Shared atoms retain their original occupancy.
No alignment, occupancy normalization or geometry optimization is performed.
Insertion codes use `CHAIN,RESIDUE:ICODE`. The command rejects duplicate atom names,
multi-model PDBs, empty selections and output collisions.

## Available ligand tools

The installed post-processing commands are limited to the two ligand refinement
wrappers, restraint generation, X-ray occupancy culling, cryo-EM automatic-weight
recovery and post-processing, conformer extraction, and the model evaluators
above. `resume_ligand_refinement.py` is run from the checkout as documented in
the root README. The density, structure and solver libraries and their regression
tests remain part of the package.
