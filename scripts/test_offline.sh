#!/bin/sh
# Run from any directory. No credentials or remote solver time are needed.
set -eu
cd "$(dirname "$0")/.."
python -m pytest \
  tests/unit tests/test_importqfit.py tests/test_solvers.py \
  tests/test_qubo_solver.py tests/test_compatibility_regressions.py \
  tests/test_command_line_tools.py tests/test_cli_remove_duplicates.py \
  tests/test_qfit_ligand.py::TestQFitLigand::test_run_qfit_ligand_quick_3nm0 \
  tests/test_qfit_ligand_synth.py::TestQfitLigandSyntheticData::test_qfit_ligand_zxi_complex_p1 \
  tests/test_quantum_offline.py tests/test_reproducibility.py \
  --timeout=900 -q "$@"
