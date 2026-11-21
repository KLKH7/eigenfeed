"""Checks on pi for both full-size networks and every alpha and beta we use."""

import numpy as np
import pytest

from src import measures, model, networks

ALPHAS = [1.0, 0.95, 0.85, 0.7, 0.5]
BETAS = [0.0, 0.25, 0.5, 0.75, 1.0]


@pytest.fixture(scope="module", params=networks.NETWORK_NAMES)
def network(request):
    """(A, deg) for each network. Loaded once and shared by the tests in this file."""
    if request.param == "snap" and not networks.SNAP_FILE.exists():
        pytest.skip("SNAP data not downloaded; run: python -m scripts.download_snap")
    return networks.load_network(request.param)


def test_snap_size():
    if not networks.SNAP_FILE.exists():
        pytest.skip("SNAP data not downloaded; run: python -m scripts.download_snap")
    A, deg = networks.load_network("snap")
    assert A.shape == (4039, 4039)
    assert A.sum() / 2 == 88234                 # each friendship is counted twice in A
    assert (A != A.T).nnz == 0                  # symmetric


@pytest.mark.parametrize("beta", BETAS)
def test_rows_of_P_sum_to_one(network, beta):
    A, deg = network
    P = model.feed_matrix(A, deg, beta)
    assert np.allclose(P.sum(axis=1), 1)


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("alpha", [0.95, 0.5])   # the two ends of the alpha < 1 range, to keep tests fast
def test_pi_is_a_distribution_and_is_stationary(network, alpha, beta):
    A, deg = network
    P = model.feed_matrix(A, deg, beta)
    pi = model.stationary(A, deg, beta, alpha)
    assert (pi >= 0).all()
    assert np.isclose(pi.sum(), 1)
    # pi G = pi, where pi G = alpha pi P + (1 - alpha)/n.
    pi_after_one_step = model.power_step(pi, P.T.tocsr(), alpha)
    assert np.abs(pi_after_one_step - pi).sum() < 1e-12


@pytest.mark.parametrize("beta", BETAS)
def test_exact_formula_is_stationary_for_P(network, beta):
    """alpha = 1: pi_i ∝ w_i s_i is non-negative, sums to 1 and satisfies pi P = pi."""
    A, deg = network
    P = model.feed_matrix(A, deg, beta)
    pi = model.stationary_exact(A, deg, beta)
    assert (pi >= 0).all()
    assert np.isclose(pi.sum(), 1)
    assert np.abs(P.T @ pi - pi).sum() < 1e-12


@pytest.mark.parametrize("beta", [0.0, 1.0])
def test_exact_formula_matches_solver(network, beta):
    """The solver needs alpha < 1, so we take alpha very close to 1.

    The gap between the two is at most of order (1 - alpha) / (1 - lambda_2), so we
    use alpha = 1 - 1e-9 and ask for agreement to 1e-5 (lambda_2 is 0.9992 on SNAP).
    """
    A, deg = network
    P = model.feed_matrix(A, deg, beta)
    pi_solver = model.stationary_solve(P, alpha=1 - 1e-9)
    pi_exact = model.stationary_exact(A, deg, beta)
    assert np.abs(pi_solver - pi_exact).sum() < 1e-5


def test_power_iteration_matches_solver(network):
    A, deg = network
    P = model.feed_matrix(A, deg, beta=0.5)
    pi_solver = model.stationary_solve(P, alpha=0.85)
    pi_power, iterations = model.stationary_power(P, alpha=0.85)
    assert np.abs(pi_power - pi_solver).sum() < 1e-10


def test_walk_is_close_to_solver(network):
    A, deg = network
    P = model.feed_matrix(A, deg, beta=0.0)
    pi_solver = model.stationary_solve(P, alpha=0.85)
    pi_walk = model.stationary_walk(P, alpha=0.85, n_steps=500_000, seed=3)
    assert np.isclose(pi_walk.sum(), 1)
    # Sampling error is about sqrt(n / steps) = 0.09 here.
    assert np.abs(pi_walk - pi_solver).sum() < 0.12


def test_degree_formula_for_apparent_share(network):
    """beta = 0, alpha = 1: apparent share of a view is exactly p * r."""
    A, deg = network
    pi = model.stationary_exact(A, deg, beta=0)
    holders = measures.connectedness_order(deg)[: int(0.2 * deg.size)]
    p = holders.size / deg.size
    r = measures.degree_ratio(deg, holders)
    assert np.isclose(measures.apparent_share(pi, holders), p * r)


def test_mixed_order_extremes(network):
    A, deg = network
    order = measures.connectedness_order(deg)
    rng = np.random.default_rng(0)
    assert (measures.mixed_order(order, 1.0, rng) == order).all()
    shuffled = measures.mixed_order(order, 0.3, rng)
    assert sorted(shuffled) == list(range(deg.size))     # every account appears exactly once


def test_simulated_network_reproduces_project_update():
    """Numbers printed by scripts/update_analysis.py and quoted in the project update."""
    A, deg = networks.load_network("simulated")
    assert deg.size == 4039 and A.sum() / 2 == 88374
    order = measures.connectedness_order(deg)
    top20 = order[: int(0.2 * deg.size)]
    expected = {  # (alpha, beta): (top-20% apparent share, p*)
        (1.0, 0.0): (0.446, 0.250), (1.0, 0.5): (0.615, 0.107), (1.0, 1.0): (0.779, 0.031),
        (0.85, 0.0): (0.409, 0.288), (0.85, 0.5): (0.553, 0.151), (0.85, 1.0): (0.691, 0.052),
        (0.5, 0.0): (0.324, 0.379), (0.5, 0.5): (0.408, 0.300), (0.5, 1.0): (0.488, 0.215),
    }
    for (alpha, beta), (share, p_star) in expected.items():
        pi = model.stationary(A, deg, beta, alpha)
        assert round(measures.apparent_share(pi, top20), 3) == share
        assert round(measures.p_star(pi, order), 3) == p_star
