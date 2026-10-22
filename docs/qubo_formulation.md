# Version scope

This document describes the corrected implementation, not the historical paper-v1 objective. Paper v1 uses ten 0.1 cardinality slack bits (M=31N+20); this implementation uses Kmax unit bits (M=31N+10+Kmax). Their energies and optima can differ. See [reproducibility](reproducibility.md).

# QUBO Formulation Notes

This document records implementation details needed to reproduce the QUBO stage
used by qFit-Quantum.

## Map Scaling and Density Inner Products

qFit-Quantum uses the same map-loading and map-scaling workflow as qFit-3.0.
After scaling, the observed density vector and conformer density vectors are used
directly to construct the QUBO data term.

For conformer density vectors `rho_i` and observed density `rho_obs`, the
implementation computes

```text
A_ij = <rho_i, rho_j>
b_i  = <rho_obs, rho_i>
```

No additional instance-specific normalization is applied to `A` or `b`. The
assembled QUBO matrix is globally rescaled before conversion to a BQM:

```text
scale = max(abs(Q).max(), 1.0)
Q_scaled = Q / scale
```

This rescaling preserves the relative weights of the data and penalty terms
while keeping the submitted BQM coefficients numerically controlled.

## Objective

The QUBO data term is derived from the ligand-density least-squares objective

```text
min_w || rho_obs - sum_i w_i rho_i ||_2^2.
```

The QUBO stage optimizes density fitting and occupancy-selection constraints. It
does not directly optimize RSCC, EDIAm, R-free, or R-work.

## Fixed Penalty Weights

The corrected implementation defaults to fixed penalty weights for paired comparisons:

```text
lambda_0 = lambda_1 = lambda_2 = lambda_3 = 100
```

For new controlled paired runs, keep these weights fixed so that the comparison uses
the common QUBO backend rather than per-instance penalty tuning.

## Unary Occupancy Encoding

Occupancies are represented on a unary grid with spacing `Delta = 0.1` and
`K = 10` bits per conformer:

```text
w_i = Delta * sum_{k=1}^{10} y_ik,    Delta = 0.1.
```

Thus each occupancy can take values in `{0.0, 0.1, ..., 1.0}`.

Unary encoding is used because each bit contributes the same occupancy
increment, making the discretized occupancy directly interpretable and keeping
the QUBO coefficient structure simple under fixed penalty weights. More compact
encodings, such as binary-weighted or domain-wall encodings, may reduce the
number of logical variables but introduce different coefficient scales or
additional consistency constraints. These alternatives are left for future work.

## Slack Variable Bit-Widths

Inequality constraints are converted into quadratic penalty terms using slack
variables. The implementation uses the following bit-widths.

| Slack | Constraint | Bit-width |
| --- | --- | --- |
| `s1` | `sum_i w_i <= 1` | 10 |
| `s2i` | `w_i <= z_i` | 10 per conformer |
| `s3i` | `w_i >= w_min z_i` | 10 per conformer |
| `s4` | `sum_i z_i <= Kmax` | `Kmax` |

The first three slacks are occupancy-related and use the same 0.1 unary grid as
the occupancy variables. The cardinality slack `s4` is different: it represents
an integer gap in the number of selected conformers and is therefore encoded
with `Kmax` unary bits rather than with the 0.1 occupancy grid.

## RSCC and EDIAm Interpretation

RSCC and EDIAm measure different aspects of model-map agreement. RSCC captures
ligand-level density correlation, whereas EDIAm measures atom-wise local density
support. Because the QUBO objective optimizes an L2 density-fitting objective and
not EDIAm directly, improved RSCC does not necessarily imply improved EDIAm.
