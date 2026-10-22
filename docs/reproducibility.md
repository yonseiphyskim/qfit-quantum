# Versions and reproduction workflow

The recovered source at commit `a59b388` and the separately preserved `paper-v1`
bundle provide historical code, reported tables, structures, maps and logs.
The correspondence between historical runs and reported metrics is under review.
Record the source revision and input hashes when evaluating or comparing runs.
Current and archived implementations are versioned separately; solver coefficients
and evaluation interfaces depend on the selected revision.

## Paired ligand evaluation

Use the same common experimental map and explicit selection for both branches:

```bash
python scripts/post/evaluate_ligand_pair.py \
  --map composite_omit_map.mtz --label 2FOFCWT,PH2FOFCWT \
  --classical classical_final.pdb --quantum quantum_final.pdb \
  --selection A,1001 --ignore-anisou --output new_pair.json
```

The command records input hashes, selections, ligand atom counts and scores
using a union ligand mask as well as each individual ligand mask. It refuses
empty selections, ambiguous residue names, undefined scores and existing output
paths. Scores are computed for the selected ligand.
For legacy PDBs with orphan ANISOU records, `--ignore-anisou` explicitly creates
a temporary isotropic derivative while retaining every original atom record;
the choice is recorded in JSON. Without that flag, malformed inputs fail.

`--edia --resolution 1.95` additionally uses qFit's atom-wise EDIA implementation
and exports conformer and occupancy-weighted values. Shared atoms are included
within each conformer; occupancy weights are not renormalized. All alternate
labels are kept. `compare_edia.py` provides migration instructions for the standalone EDIA CLI.

For standalone EDIA on a prepared CCP4 map:

```bash
edia prepared_map.ccp4 1.95 final.pdb --selection A,1001 --json new_edia.json
```

## Refinement

Use a fresh working directory with copies of input models and reflections.
The published protocol specifies Phenix 1.21.2-5419; recent local checks used
2.1-6048. Record the actual version with each result.
`qfit_final_refine_ligand.sh` now honors custom model/ligand arguments, passes
selected observation and R-free labels, detects legacy versus Phenix 2.x PHIL
syntax, stops on command failure, and refuses stale final outputs. With modern
Phenix, missing free flags require preparation of an explicitly recorded free
set beforehand. It removes atom records below 0.10 after refinement without
occupancy redistribution. Record the Phenix version, settings and output hashes for each refinement.

## Distribution and tests

See [Docker](docker.md). Offline tests cover numerical constraints, repeated
QP calls, exact QUBO energies, packaging, representative ligand pipelines,
mocked Phenix orchestration, occupancy cleanup and EDIA aggregation. D-Wave
submissions remain opt-in.

Legacy protein functionality and test fixtures are retained for regression
coverage. Experimental penalty sweeps require explicit input paths and are not
claimed as experiments performed for paper v1. Upstream licenses are preserved.

Ligand EDIA evaluation extracts a periodic local map with 12 Å padding and retains
the full-map mean and standard deviation. This supports ligand coordinates outside
the canonical unit cell without indexing or wrapping the density grid incorrectly.

## Current implementation settings
The current QUBO implements the printed P1--P4 squares, 0.1 grid, ten bits for
all slacks, and 31N+20 variables. The documented restricted cardinality-slack
range is retained. Keep solver responses and configuration alongside each output to track stochastic runs.

Ligand BIC remains off by default; X-ray Kmax=3 and cryo-EM Kmax=2, the 0.002
QP filter, 0.2 minimum selection occupancy, and direct-coordinate duplicate
criterion are retained. Penalties default to 100; omit experimental penalty
and time-limit environment overrides when running the paper protocol.

The paired evaluator already uses one common map, combined-footprint scaling,
and a common extracted map volume for RSCC, and the same EDIA implementation
for both final models. It additionally supports `--classical-strain-json` and
`--quantum-strain-json`: each JSON must contain `method`, `library_version`, and
`energies` mapping every final altloc to its torsion-library energy in kcal/mol.
Strain is summed using the actual final PDB conformer occupancies. Shared atoms
do not become another conformer, missing or extra altlocs are errors, and no
minimum or silent renormalization is substituted. These inputs must come from
the specified torsion-library method; the aggregator does not generate them.
Provide the torsion-library executable/database and its version separately.

## Checkpoints and cryo-EM execution

Candidate checkpoints preserve coordinates, B factors, density arrays and input
context before selection. Saved solver responses can be replayed offline, and
X-ray refinement can resume in a new attempt directory after interruption.
Recovery tests cover interruption and retry of Phenix refinement.

For cryo-EM ligand runs, use `-em_lig` to resolve Kmax=2 before checkpoint
validation; `-em` alone selects electron scattering without that ligand preset.
Paired cryo-EM evaluation requires `--em` for electron-scattering map scaling
and RSCC. This flag does not introduce an independently validated cryo-EM EDIA
model. The cryo-EM refinement wrapper preserves Phenix occupancies, runs five
cycles and fails explicitly when refinement fails or expected outputs are absent.
