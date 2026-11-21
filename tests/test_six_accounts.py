"""The six-account example (A-B, A-C, A-D, B-E, B-F), where everything can be done by hand."""

import numpy as np

from src import model, networks


def test_degrees():
    A, deg = networks.six_account_example()
    assert deg.tolist() == [3, 3, 1, 1, 1, 1]


def test_eigenvalues():
    A, deg = networks.six_account_example()
    eigenvalues = model.feed_eigenvalues(A, deg, beta=0)
    expected = [1, 2 / 3, 0, 0, -2 / 3, -1]
    assert np.allclose(eigenvalues, expected, atol=1e-12)


def test_stationary_distribution():
    A, deg = networks.six_account_example()
    pi = model.stationary_exact(A, deg, beta=0)
    assert np.allclose(pi, [0.3, 0.3, 0.1, 0.1, 0.1, 0.1])


def test_stationary_is_fixed_by_P():
    A, deg = networks.six_account_example()
    P = model.feed_matrix(A, deg, beta=0).toarray()
    pi = model.stationary_exact(A, deg, beta=0)
    assert np.allclose(pi @ P, pi)


def test_solver_matches_dense_G():
    """With random exposure, the sparse solve must give a fixed point of the dense G."""
    A, deg = networks.six_account_example()
    P = model.feed_matrix(A, deg, beta=0)
    for alpha in [0.95, 0.85, 0.5]:
        pi = model.stationary_solve(P, alpha)
        G = model.exposure_matrix(P, alpha)
        assert np.allclose(pi @ G, pi)
        assert np.isclose(pi.sum(), 1)


def test_walk_time_average():
    """Ergodic theorem: a long walk spends about pi_i of its time at account i.

    The feed alone is periodic here (eigenvalue -1), yet the time-average still converges.
    """
    A, deg = networks.six_account_example()
    P = model.feed_matrix(A, deg, beta=0)
    visits = model.stationary_walk(P, alpha=1.0, n_steps=200_000, seed=0, start=2)
    assert np.allclose(visits, [0.3, 0.3, 0.1, 0.1, 0.1, 0.1], atol=0.01)
