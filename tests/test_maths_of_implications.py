"""Checks for the three mathematical statements behind the implications (task 16)."""

import networkx as nx
import numpy as np
import pytest

from scripts import task12_which_structure as task12
from scripts import task16_maths_of_implications as task16
from src import measures, model, networks


@pytest.fixture(scope="module")
def small():
    graph = nx.connected_watts_strogatz_graph(300, 6, 0.05, seed=1)
    A, deg = networks.adjacency_and_degrees(graph)
    holders = measures.connectedness_order(deg)[:60]
    return graph, A, deg, holders


@pytest.mark.parametrize("beta", [0.0, 0.7])
@pytest.mark.parametrize("alpha", [1.0, 0.85, 0.3])
def test_distortion_is_n_times_covariance(small, alpha, beta):
    _, A, deg, holders = small
    pi = model.stationary(A, deg, beta, alpha)
    distortion = measures.apparent_share(pi, holders) - holders.size / deg.size
    assert np.isclose(distortion, task16.distortion_as_covariance(pi, holders))


def test_a_random_view_is_seen_at_its_true_share_on_average(small):
    """E[pi(H)] = p when H is a uniformly random set: average over many draws."""
    _, A, deg, _ = small
    pi = model.stationary(A, deg, 1.0, 0.85)
    shares = measures.random_view_shares(pi, 60, 4000, seed=1)
    assert abs(shares.mean() - 60 / deg.size) < 0.002


@pytest.mark.parametrize("eps", [0.01, 0.15, 0.5])
def test_switch_on_form_of_the_exact_formula(small, eps):
    _, A, deg, holders = small
    eigenvalues, weights = model.spectral_weights(A, deg, 0.0, holders)
    exact = measures.apparent_share(model.stationary(A, deg, 0.0, 1 - eps), holders)
    formula = weights[0] + np.sum(weights[1:] * task16.switched_on(eigenvalues[1:], eps))
    assert np.isclose(formula, exact)


def test_half_exposure():
    for eigenvalue in [0.0, 0.5, 0.9, 0.999]:
        eps = task16.half_exposure(eigenvalue)
        assert np.isclose(task16.switched_on(np.array([eigenvalue]), eps)[0], 0.5)


def test_slope_at_zero_random_exposure(small):
    """d pi(H) / d eps at eps = 0 equals sum_{j >= 2} a_j / (1 - lambda_j)."""
    _, A, deg, holders = small
    eigenvalues, weights = model.spectral_weights(A, deg, 0.0, holders)
    slope = np.sum(weights[1:] / (1 - eigenvalues[1:]))
    # Change in the share for a tiny eps, written as a sum so no accuracy is lost to rounding.
    step = 1e-6
    change = np.sum(weights[1:] * task16.switched_on(eigenvalues[1:], step))
    assert np.isclose(change / step, slope, rtol=1e-3)


def test_cheeger_upper_bound_and_bottleneck_ratio(small):
    """1 - lambda_2 <= 2 Phi(S) for a set with at most half the stationary mass."""
    _, A, deg, _ = small
    members = np.arange(100)                           # an arc of the ring: few links leave it
    phi = task16.bottleneck_ratio(A, deg, 0.0, members)
    # For beta = 0 the ratio is (friendships leaving S) / (sum of degrees in S).
    inside = np.zeros(deg.size)
    inside[members] = 1
    leaving = inside @ (A @ (1 - inside))
    assert np.isclose(phi, leaving / deg[members].sum())
    assert deg[members].sum() <= deg.sum() / 2
    lambda_2, _ = model.extreme_feed_eigenvalues(A, deg, 0.0)
    assert 1 - lambda_2 <= 2 * phi


def test_rewiring_inside_communities_keeps_every_bottleneck_ratio(small):
    graph, A, deg, _ = small
    communities, community_of = task12.find_communities(graph)
    rewired = task12.restricted_rewiring(graph.copy(), community_of, "within", seed=1)
    A_rewired, deg_rewired = networks.adjacency_and_degrees(rewired, nodelist=sorted(rewired.nodes()))
    assert abs(A_rewired - A).sum() > 0                # the network did change
    for community in communities:
        members = np.array(sorted(community))
        assert np.isclose(task16.bottleneck_ratio(A, deg, 0.0, members),
                          task16.bottleneck_ratio(A_rewired, deg_rewired, 0.0, members))
