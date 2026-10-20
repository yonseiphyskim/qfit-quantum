"""Regression tests for occupancy constraints, solver reuse, and packaging."""
from importlib.metadata import distribution
from unittest.mock import patch

import cvxpy as cp
import numpy as np
import pytest

from qfit.solvers import CVXPYSolver


@pytest.mark.parametrize("threshold,cardinality", [(0, 1), (0, 0), (0.2, 1)])
def test_miqp_occupancies_are_nonnegative(threshold, cardinality):
    # Without w >= 0, correlated models allow a negative second occupancy.
    solver = CVXPYSolver(np.array([1., 0.]), np.array([[1., 1.], [1., 2.]]))
    solver.solve_miqp(threshold=threshold, cardinality=cardinality)
    assert np.min(solver.weights) >= -1e-6
    assert solver.weights.sum() <= 1 + 1e-6
    if cardinality:
        assert np.count_nonzero(solver.weights > 1e-6) <= cardinality
    np.testing.assert_allclose(solver.weights, [0.5, 0.], atol=1e-3)
    assert solver.objective_value == pytest.approx(0.5, abs=1e-6)


@pytest.mark.parametrize("split_threshold", [1, 2, 3, 3000])
def test_qp_reuse_and_split_objective_matches_returned_weights(split_threshold):
    target = np.array([1., 1., 2.])
    # Include a duplicate to exercise reconstruction of the full weight vector.
    models = np.array([[1., 0., 0.], [0., 1., 0.], [1., 0., 0.]])
    solver = CVXPYSolver(target, models)
    for _ in range(2):
        solver.solve_qp(split_threshold=split_threshold)
        residual = solver.weights @ models - target
        assert solver.objective_value == pytest.approx(residual @ residual, abs=1e-6)
        assert solver.weights[2] == 0
        assert np.min(solver.weights) >= -1e-6
        assert solver.weights.sum() <= 1 + 1e-6
        np.testing.assert_allclose(solver.weights, [0.5, 0.5, 0.], atol=1e-3)


@pytest.mark.parametrize("split_threshold", [0, -1])
def test_invalid_split_threshold(split_threshold):
    solver = CVXPYSolver(np.ones(1), np.ones((1, 1)))
    with pytest.raises(ValueError, match="split_threshold"):
        solver.solve_qp(split_threshold=split_threshold)


def test_installed_console_entrypoints_load():
    for entry in distribution("qfit").entry_points:
        if entry.group == "console_scripts":
            assert callable(entry.load()), entry.name


@pytest.mark.parametrize("backend", ["SCIP", "ECOS_BB"])
def test_miqp_backend_known_optimum(backend):
    import qfit.solvers as solvers
    if not hasattr(solvers, "_solve_miqp_with_fallback"):
        pytest.skip("This baseline only supports SCIP")
    if backend not in cp.installed_solvers():
        pytest.skip(f"Optional backend {backend} is not installed")
    solver = CVXPYSolver(np.array([2., 3., 7.]), np.diag([6., 9., 21.]))
    with patch("qfit.solvers.cp.installed_solvers", return_value=[backend]):
        solver.solve_miqp(threshold=0.2, cardinality=2)
    np.testing.assert_allclose(solver.weights, [0., 1/3, 1/3], atol=1e-3)
    assert solver.objective_value == pytest.approx(4., abs=1e-4)
