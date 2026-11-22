"""Checks for the feed-bias extension (task 14)."""

import networkx as nx
import numpy as np
import pytest

from scripts import task14_feed_bias as task14
from src import measures, model, networks


def small_graph():
    return nx.connected_watts_strogatz_graph(300, 6, 0.05, seed=1)


def alpha_1_share(graph, beta):
    A, deg = networks.adjacency_and_degrees(graph, nodelist=sorted(graph.nodes()))
    return task14.shares(A, deg, beta, 0.85, task14.top_holders(deg))[0]


def test_shares_are_consistent():
    A, deg = networks.adjacency_and_degrees(small_graph())
    holders = task14.top_holders(deg)
    for beta in [0.0, 0.5, 1.0]:
        limit, exact, shortcut = task14.shares(A, deg, beta, 0.85, holders)
        p = holders.size / deg.size
        assert np.isclose(shortcut, 0.85 * limit + 0.15 * p)
        assert p < exact < limit          # random exposure pulls the share towards p


def test_spectral_formula_is_exact_for_a_biased_feed():
    A, deg = networks.adjacency_and_degrees(small_graph())
    holders = task14.top_holders(deg)
    for beta in [0.5, 1.0]:
        eigenvalues, weights = model.spectral_weights(A, deg, beta, holders)
        exact = measures.apparent_share(model.stationary(A, deg, beta, 0.85), holders)
        assert np.isclose(model.share_from_spectrum(eigenvalues, weights, 0.85), exact)


def test_rewiring_moves_the_alpha_1_share_only_when_the_feed_is_biased():
    """Degrees fix the alpha = 1 share at beta = 0; for beta > 0 friends' degrees matter too."""
    original = small_graph()
    rewired = small_graph()
    nx.connected_double_edge_swap(rewired, nswap=600, seed=1)
    assert dict(rewired.degree()) == dict(original.degree())
    assert np.isclose(alpha_1_share(rewired, 0.0), alpha_1_share(original, 0.0))
    assert not np.isclose(alpha_1_share(rewired, 1.0), alpha_1_share(original, 1.0))
