"""Checks that each kind of restricted rewiring preserves what it claims to preserve."""

import networkx as nx
import pytest

from scripts import task12_which_structure as task12
from src import networks

pytestmark = pytest.mark.skipif(
    not networks.LASTFM_FILE.exists(),
    reason="LastFM data not downloaded; run: python -m scripts.download_snap",
)


@pytest.fixture(scope="module")
def original():
    graph = networks.lastfm_graph()
    communities, community_of = task12.find_communities(graph)
    return graph, communities, community_of


def friends_inside(graph, community_of):
    """For every account, how many of its friends are in its own community."""
    return {a: sum(community_of[b] == community_of[a] for b in graph[a]) for a in graph}


def links_between(graph, community_of):
    """Number of friendships joining each pair of communities."""
    counts = {}
    for a, b in graph.edges():
        pair = tuple(sorted((community_of[a], community_of[b])))
        counts[pair] = counts.get(pair, 0) + 1
    return counts


@pytest.mark.parametrize("mode", task12.MODES)
def test_degrees_and_connectedness_are_kept(original, mode):
    graph, _, community_of = original
    rewired = task12.restricted_rewiring(networks.lastfm_graph(), community_of, mode, seed=1)
    assert dict(rewired.degree()) == dict(graph.degree())
    assert nx.is_connected(rewired)
    assert set(map(frozenset, rewired.edges())) != set(map(frozenset, graph.edges()))


def test_within_keeps_the_communities_exactly(original):
    graph, communities, community_of = original
    rewired = task12.restricted_rewiring(networks.lastfm_graph(), community_of, "within", seed=1)
    assert friends_inside(rewired, community_of) == friends_inside(graph, community_of)
    assert links_between(rewired, community_of) == links_between(graph, community_of)
    # Cross-community friendships are not touched at all.
    crossing = lambda g: {frozenset(e) for e in g.edges() if community_of[e[0]] != community_of[e[1]]}
    assert crossing(rewired) == crossing(graph)
    assert nx.average_clustering(rewired) < 0.5 * nx.average_clustering(graph)


def test_between_keeps_the_inside_of_every_community(original):
    graph, communities, community_of = original
    rewired = task12.restricted_rewiring(networks.lastfm_graph(), community_of, "between", seed=1)
    inside = lambda g: {frozenset(e) for e in g.edges() if community_of[e[0]] == community_of[e[1]]}
    assert inside(rewired) == inside(graph)
    assert friends_inside(rewired, community_of) == friends_inside(graph, community_of)
    assert links_between(rewired, community_of) != links_between(graph, community_of)
