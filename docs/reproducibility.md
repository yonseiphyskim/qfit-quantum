# Versions, archived results, and corrected evaluation

The historical benchmark source is commit a59b388, recovered from Git and
corroborated by 37 complete Python 3.9 module bytecode matches from the old
Linux experiment directory. The solver cache records source timestamp
2025-11-18; filenames and line tables were excluded from semantic comparison.
This establishes a recovered historical implementation, not a per-job signed
attestation. Original solver bitstrings and cloud job records were not retained.

The separate `paper-v1` evidence bundle preserves the 83-entry table, four
cryo-EM table entries, original structures, logs, maps, source candidates,
copy hashes and recovery evidence. Its README describes unresolved provenance.
It is an archival bundle, not a claim that every printed method and result has
been validated. Historical source and original results must never be rewritten
to resemble this corrected implementation.

## Confirmed issues in the published comparison

The archived table reproduces 62/83 RSCC improvements, 66/83 strain reductions,
73/83 EDIAm reductions, 28 matched-count cases and 70 quantum ensembles of at
most three conformers. Reproducing a summary is not validation of its metric.

* All 83 classical RSCC values match the average of all rows in the per-entry
  residue CSV, whereas 82 quantum values match the target ligand row. The 5SD4
  quantum table value does not match its saved target row. Those published
  RSCC differences compare different scopes.
* All 83 classical values labelled EDIAm match whole-residue CSV means from
  the EDIA-like comparison path, not ligand molecular EDIA. Quantum-side
  full metric provenance is not yet recovered.
* Per-conformer strain workbooks match the table's minimum conformer strain
  for 80 classical and 79 quantum entries, rather than its claimed weighted
  aggregation. Several identifiers have inconsistent correspondence. Do not
  silently shift rows or overwrite the published numbers.
* The recovered original cardinality quadratic, after symmetrization, is
  lambda4 * [Z² + (1+Delta)ZT + Delta*T² - 2*Kmax*Z - 2*Kmax*Delta*T + Kmax²],
  where Z=sum(z) and T=sum(cardinality slack bits). This is not the printed
  lambda4*(Z+Delta*T-Kmax)². Later versions first changed to ten integer slack
  bits, then to Kmax integer bits. Matching M=31N+20 alone is insufficient.

These historical discrepancies are recorded as provenance findings. The current
implementation target is the published method; this work does not edit the manuscript.
The current code follows the printed paper equations, including ten 0.1
cardinality slack bits, with independent energy-equation tests. Do not attribute new outputs to the original experiment.

## New paired ligand evaluation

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
paths. It never averages the surrounding protein into a ligand score.
For legacy PDBs with orphan ANISOU records, `--ignore-anisou` explicitly creates
a temporary isotropic derivative while retaining every original atom record;
the choice is recorded in JSON. Without that flag, malformed inputs fail.

`--edia --resolution 1.95` additionally uses qFit's atom-wise EDIA implementation
and exports conformer and occupancy-weighted values. This is a new evaluation,
not a reconstruction of the table's EDIA-like metric. Shared atoms are included
within each conformer; occupancy weights are not renormalized. All alternate
labels are kept. `compare_edia.py` now fails with migration instructions rather
than silently writing a different metric under an EDIA heading.

For standalone EDIA on a prepared CCP4 map:

```bash
edia prepared_map.ccp4 1.95 final.pdb --selection A,1001 --json new_edia.json
```

## Refinement

Use a fresh working directory with copies of input models and reflections.
`qfit_final_refine_ligand.sh` now honors custom model/ligand arguments, passes
selected observation and R-free labels, detects legacy versus Phenix 2.x PHIL
syntax, stops on command failure, and refuses stale final outputs. With modern
Phenix, missing free flags require preparation of an explicitly recorded free
set beforehand. It removes atom records below 0.10 after refinement without
occupancy redistribution. It does not implement every historical batch-script
choice or recreate lost versions. Re-refinement creates new results.

## Distribution and tests

See [Docker](docker.md). Offline tests cover numerical constraints, repeated
QP calls, exact QUBO energies, packaging, representative ligand pipelines,
mocked Phenix orchestration, occupancy cleanup and EDIA aggregation. D-Wave
submissions remain opt-in. A successful container is not evidence for the
validity of the paper's old statistical conclusions.

Legacy protein functionality and test fixtures are retained for regression
coverage. Experimental penalty sweeps require explicit input paths and are not
claimed as experiments performed for paper v1. Upstream licenses are preserved.

Ligand EDIA evaluation extracts a periodic local map with 12 Å padding and retains
the full-map mean and standard deviation. This supports ligand coordinates outside
the canonical unit cell without indexing or wrapping the density grid incorrectly.

## Paper-method alignment (2026-10-22)

The manuscript is the specification and is not edited by this code work.
The current QUBO implements the printed P1--P4 squares, 0.1 grid, ten bits for
all slacks, and 31N+20 variables. The documented restricted cardinality-slack
range is retained. The historical archive is unchanged. Numerical agreement
with the equations does not imply identical stochastic outputs or table values.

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
The original torsion-library executable/database remains unrecovered.

## Validation status (2026-10-23)

Candidate checkpoints preserve coordinates, B factors, density arrays and input
context before selection. Saved solver responses can be replayed offline, and
X-ray refinement can resume in a new attempt directory after interruption.
Recovery tests include an interrupted real Phenix refinement and a successful
retry; these establish recovery behavior, not reproduction of the paper tables.

For cryo-EM ligand runs, use `-em_lig` to resolve Kmax=2 before checkpoint
validation; `-em` alone selects electron scattering without that ligand preset.
Paired cryo-EM evaluation requires `--em` for electron-scattering map scaling
and RSCC. This flag does not introduce an independently validated cryo-EM EDIA
model. The cryo-EM refinement wrapper preserves Phenix occupancies, runs five
cycles and fails explicitly when refinement fails or expected outputs are absent.

Fresh end-to-end checks of the main-text cases 7L0K and 8P78 are in progress.
Both candidate generation and selection have completed; final paired evaluation
is pending. A preliminary 8P78 run using historical Kmax=3 failed during Phenix
minimization and is excluded from the paper-protocol comparison. The corrected
Kmax=2 run is tracked separately. The current environment uses Phenix 2.1-6048,
whereas the paper used 1.21.2-5419. A single heuristic selection per case cannot
establish stochastic variability, and these checks do not reproduce all 83
benchmark entries or the unavailable torsion-library strain calculation.
