"""Checks for the second real network (SNAP LastFM Asia) and its rewiring."""

import networkx as nx
import numpy as np
import pytest

from scripts import task11_second_network
from src import measures, model, networks

pytestmark = pytest.mark.skipif(
    not networks.LASTFM_FILE.exists(),
    reason="LastFM data not downloaded; run: python -m scripts.download_snap",
)


def test_lastfm_size_and_symmetry():
    A, deg = networks.load_network("lastfm")
    assert A.shape == (networks.LASTFM_NODES, networks.LASTFM_NODES)
    assert A.sum() == 2 * networks.LASTFM_EDGES      # every friendship is counted twice
    assert abs(A - A.T).sum() == 0
    assert deg.min() >= 1
    assert nx.is_connected(networks.lastfm_graph())


@pytest.mark.parametrize("alpha", [1.0, 0.85, 0.5])
def test_pi_is_stationary_on_lastfm(alpha):
    A, deg = networks.load_network("lastfm")
    pi = model.stationary(A, deg, 0.0, alpha)
    P = model.feed_matrix(A, deg, 0.0)
    after_one_step = alpha * (P.T @ pi) + (1 - alpha) / deg.size
    assert pi.min() > 0
    assert np.isclose(pi.sum(), 1)
    assert np.allclose(after_one_step, pi, atol=1e-12)


def test_degree_formula_for_apparent_share_on_lastfm():
    """At alpha = 1 the apparent share of a view is p r."""
    A, deg = networks.load_network("lastfm")
    holders = measures.connectedness_order(deg)[:int(0.2 * deg.size)]
    p = holders.size / deg.size
    share = measures.apparent_share(model.stationary(A, deg, 0.0, 1.0), holders)
    assert np.isclose(share, p * measures.degree_ratio(deg, holders))


def test_rewiring_keeps_degrees_and_connectedness():
    original = networks.lastfm_graph()
    rewired = task11_second_network.rewired_lastfm(0.1, seed=1)
    assert dict(rewired.degree()) == dict(original.degree())
    assert nx.is_connected(rewired)
    assert set(rewired.edges()) != set(original.edges())
