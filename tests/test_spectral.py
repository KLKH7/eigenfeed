"""Checks on the eigenvalue formula for apparent share and on the error bound (task 9)."""

import networkx as nx
import numpy as np
import pytest

from src import measures, model, networks


def small_networks():
    """Two small networks where the dense eigen-decomposition is instant."""
    six = networks.six_account_example()
    graph = nx.barabasi_albert_graph(200, 3, seed=4)
    return {"six accounts": six, "small BA": networks.adjacency_and_degrees(graph)}


@pytest.mark.parametrize("name", ["six accounts", "small BA"])
@pytest.mark.parametrize("beta", [0.0, 1.0])
@pytest.mark.parametrize("alpha", [0.95, 0.5])
def test_spectral_formula_and_bound(name, beta, alpha):
    A, deg = small_networks()[name]
    n = deg.size
    holders = measures.connectedness_order(deg)[: max(1, n // 5)]
    pi1 = model.stationary_exact(A, deg, beta)
    limit = measures.apparent_share(pi1, holders)
    eigenvalues, weights = model.spectral_weights(A, deg, beta, holders)

    # The weights add up to the true size of the view, and the first one is its alpha = 1 share.
    assert np.isclose(weights.sum(), holders.size / n)
    assert np.isclose(weights[0], limit)

    # The spectral formula reproduces the solver.
    exact = measures.apparent_share(model.stationary(A, deg, beta, alpha), holders)
    assert np.isclose(model.share_from_spectrum(eigenvalues, weights, alpha), exact)

    # The bound really is an upper bound on the approximation error.
    p = holders.size / n
    approx = measures.approximate_share(p, limit / p, alpha)
    slem = max(abs(eigenvalues[1]), abs(eigenvalues[-1]))
    bound = model.approximation_error_bound(pi1, limit, slem, alpha)
    assert abs(approx - exact) <= bound + 1e-12
