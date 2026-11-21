"""Checks for the corrected shortcut (task 13)."""

import networkx as nx
import numpy as np
import pytest

from scripts import task13_corrected_shortcut as task13
from src import measures, model, networks


@pytest.fixture(scope="module")
def small_network():
    """A small network with friend circles (so the shortcut is noticeably wrong)."""
    graph = nx.connected_watts_strogatz_graph(300, 6, 0.05, seed=1)
    A, deg = networks.adjacency_and_degrees(graph)
    holders = measures.connectedness_order(deg)[:60]
    return A, deg, holders


@pytest.mark.parametrize("alpha", [0.95, 0.85, 0.5])
def test_no_correction_is_the_shortcut_and_full_correction_is_exact(small_network, alpha):
    A, deg, holders = small_network
    p = holders.size / deg.size
    eigenvalues, weights = model.spectral_weights(A, deg, 0.0, holders)
    exact = measures.apparent_share(model.stationary(A, deg, 0.0, alpha), holders)
    shortcut = measures.approximate_share(p, measures.degree_ratio(deg, holders), alpha)
    assert np.isclose(model.corrected_share(p, eigenvalues[:1], weights[:1], alpha), shortcut)
    assert np.isclose(model.corrected_share(p, eigenvalues, weights, alpha), exact)


def test_weights_add_up_to_the_true_share(small_network):
    """sum_j a_j = p; the correction relies on this."""
    A, deg, holders = small_network
    _, weights = model.spectral_weights(A, deg, 0.0, holders)
    assert np.isclose(weights.sum(), holders.size / deg.size)


def test_sparse_solver_gives_the_same_correction(small_network):
    A, deg, holders = small_network
    p = holders.size / deg.size
    m = 10
    eigenvalues, weights = model.spectral_weights(A, deg, 0.0, holders)
    sparse_values, sparse_weights = model.leading_spectral_weights(A, deg, 0.0, holders, m)
    assert np.allclose(sparse_values, eigenvalues[:m + 1])
    dense = model.corrected_share(p, eigenvalues[:m + 1], weights[:m + 1], 0.85)
    sparse = model.corrected_share(p, sparse_values, sparse_weights, 0.85)
    assert np.isclose(dense, sparse)


def test_errors_after_m_terms_and_terms_needed():
    terms = np.array([0.5, 0.2, -0.1, 0.05])
    errors = task13.errors_after_m_terms(terms, np.arange(4))
    assert np.allclose(errors, [0.65, 0.15, -0.05, 0.05, 0.0])
    assert task13.terms_needed(errors, 0.1) == 2
    assert task13.terms_needed(errors, 0.01) == 4
    assert task13.terms_needed(errors, 1.0) == 0
