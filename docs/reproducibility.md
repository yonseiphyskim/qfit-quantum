# Versions and reproduction workflow

Record the source revision, candidate checkpoint, input hashes, solver settings
and actual Phenix version with every run. The current comparison comprises
135 X-ray and 15 cryo-EM cases evaluated across classical, hybrid and single-seed SA.

For `5A92_A_1295`, the SA and Hybrid BQM hashes differ. A comparison of the
retained BQM files found differences in 140 linear biases, with a maximum
absolute difference of 4.44 × 10⁻¹⁶. The quadratic coefficients and offset
were identical. The full model comparison includes this entry. Comparisons
that require matching BQM hashes exclude it.

## Three-model ligand evaluation

Evaluate all three final models together against one common experimental map:

```bash
evaluate_ligand_models.py \
  --map composite_omit_map.mtz --label 2FOFCWT,PH2FOFCWT \
  --model classical=classical_final.pdb --model quantum=quantum_final.pdb \
  --model sa=sa_final.pdb --selection A,1001 \
  --edia --resolution 1.95 --output new_metrics.json
```

Use `--em` for cryo-EM. `RSCC_common_mask` uses the union of all three selected
ligands and is the primary score. Individual-mask RSCC is retained as an auxiliary.
The command records input hashes, selection, atom counts and modality and refuses
undefined scores or existing output files. For two-model work, supplying two models
uses their two-model union; those scores do not replace a three-model evaluation.

For legacy PDBs with orphan ANISOU records, `--ignore-anisou` explicitly creates
a temporary isotropic derivative while retaining original atom records. The choice
is recorded in JSON. Without that flag, malformed inputs fail.

`--edia` uses qFit's atom-wise EDIA implementation and exports conformer and
occupancy-weighted values. Shared atoms are included within each conformer;
occupancy weights are not renormalized. Standalone atom-wise EDIA is available as:

```bash
edia prepared_map.ccp4 1.95 final.pdb --selection A,1001 --json new_edia.json
```

See [post-processing](../scripts/post/README.md) for multi-case calls, conformer
extraction and the distinction between ligand evaluation and other utilities.

## Refinement

Use a fresh working directory with copies of the input models and reflections.
The benchmark used Phenix 2.1-6048. Record the Phenix version, settings and
output hashes for each refinement.

`qfit_final_refine_ligand.sh` accepts custom model and ligand paths, detects
the Phenix PHIL syntax, and passes the selected observation and R-free labels.
Use reflections with a recorded free set. The wrapper stops on command failure
or if any Phenix `*_002.pdb`, `*_002.mtz` or `*_002.log` output already exists.
After refinement it removes atom records below 0.10 occupancy without
redistribution. The final copy step can overwrite existing `*_qFit_ligand.pdb`,
`*_qFit_ligand.mtz` and `*_qFit_ligand.log` files.

## Distribution and tests

See [Docker](docker.md). Offline tests cover numerical constraints, repeated
QP calls, exact QUBO energies, packaging, representative ligand pipelines,
mocked Phenix orchestration, occupancy cleanup and EDIA aggregation. D-Wave
submissions remain opt-in.

Shared protein/ligand library functionality and test fixtures are retained for
regression coverage. The distributed post-processing tools target the ligand
workflow described above. Upstream licenses are preserved.

Ligand EDIA evaluation extracts a periodic local map with 12 Å padding and retains
the full-map mean and standard deviation. This supports ligand coordinates outside
the canonical unit cell without indexing or wrapping the density grid incorrectly.

## Current implementation settings
The current QUBO uses a 0.1 occupancy grid and an integer cardinality slack:
31N+10+Kmax variables. Cardinality penalties can vanish for every count up to
Kmax. Keep solver responses and configuration alongside each output.

Ligand BIC remains off by default. The X-ray and `-em` cryo-EM benchmarks use
Kmax=3, the 0.002 QP filter and a 0.2 selection threshold. The QUBO threshold is
a soft penalty, while classical MIQP enforces its constraints. Penalties default
to 100. SA uses seed1729, 128 reads and 2000 sweeps in one call.

The paired evaluator already uses one common map, combined-footprint scaling,
and a common extracted map volume for RSCC, and the same EDIA implementation
for both final models. It additionally supports `--classical-strain-json` and
`--quantum-strain-json`. Each JSON must identify the final PDB by `pdb_sha256`
and match the requested `selection`. Both evaluators require a common `method`,
`library_version` and `unit`, and an `energies` entry for each final altloc.
Strain is summed using the actual final PDB conformer occupancies. Shared atoms
do not become another conformer, missing or extra altlocs are errors, and no
minimum or silent renormalization is substituted. These inputs must come from
the specified torsion-library method; the aggregator does not generate them.
The pinned upstream installer and the exact-coordinate calculation adapter are in
[`scripts/strain`](../scripts/strain/); see the README for the command and attribution.

## Checkpoints and cryo-EM execution

Candidate checkpoints preserve coordinates, B factors, density arrays and input
context before selection. Saved solver responses can be replayed offline, and
X-ray refinement can resume in a new attempt directory after interruption.
Recovery tests cover interruption and retry of Phenix refinement.

For the cryo-EM benchmark use `-em` (electron scattering, Kmax=3).
`-em_lig` is a separate Kmax=2 preset. Evaluation also requires `--em`.
The refinement wrapper runs five cycles with automatic weight search and electron
scattering, then culls non-water residues at occupancy <0.09 using the archived
qFit redistribution rule. Only residues containing a below-cutoff atom are
redistributed. The target ligand receives the minimal PDB precision repair when
rounding causes a small occupancy sum excess. Coordinates and B factors are preserved.
Verified restraint CIFs can be supplied explicitly and must be shared by all methods.

Use `evaluate_ligand_models.py` with all three final models for a three-way union
mask. Report the final occupancy-weighted EDIAm and strain without renormalization.
The X-ray refinement wrapper retains its existing occupancy cleanup protocol.

## Hybrid request-time policy

The documented archived benchmark runner requested
`ceil(max(3, sampler.min_time_limit(bqm)))` seconds for each BQM. The X-ray
requests were 3 s for 124 entries, 4 s for five, 5 s for four, 6 s for one and
7 s for one. Cryo-EM requests were 3 s for eight entries and 4 s for seven.

The current CLI passes `QFIT_DWAVE_TIME_LIMIT` when it is set. Without it, the
service chooses its default; the CLI does not implement the runner's rounding
rule automatically. The companion data archive retains returned server runtimes
and recorded BQM hashes; the original request-time fields and serialized BQM
coefficients are not available there. The schedule above describes the documented
historical runner and is not a reconstruction from the returned runtime fields. To reproduce the archived schedule, use the run-specific
recorded request or compute the rule for the actual BQM before submission.
Do not apply 3 s unconditionally to larger problems. Requested time limits,
returned server `run_time` and client wall time are separate quantities.
