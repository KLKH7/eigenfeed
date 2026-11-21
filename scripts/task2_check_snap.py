"""Task 2: load SNAP as an undirected graph and confirm its size and connectedness."""

import networkx as nx
import pandas as pd

from src import networks

RESULTS = networks.REPO_ROOT / "results"


def describe(name, graph):
    """Basic facts about a network, as one table row."""
    degrees = [d for _, d in graph.degree()]
    return {
        "network": name,
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "connected": nx.is_connected(graph),
        "mean_degree": sum(degrees) / len(degrees),
        "max_degree": max(degrees),
        "min_degree": min(degrees),
        # Clustering = how often two friends of the same account are friends themselves.
        # High clustering means tight friend circles.
        "average_clustering": nx.average_clustering(graph),
        "bipartite": nx.is_bipartite(graph),
    }


def main():
    snap = networks.snap_graph()
    simulated = networks.simulated_graph()

    # The three facts we were asked to confirm.
    assert snap.number_of_nodes() == networks.SNAP_NODES, snap.number_of_nodes()
    assert snap.number_of_edges() == networks.SNAP_EDGES, snap.number_of_edges()
    assert nx.is_connected(snap)
    assert not snap.is_directed()
    print("SNAP confirmed: 4,039 nodes, 88,234 edges, undirected and connected.\n")

    table = pd.DataFrame([describe("snap", snap), describe("simulated", simulated)])
    table.to_csv(RESULTS / "network_stats.csv", index=False)
    print(table.T.to_string(header=False))


if __name__ == "__main__":
    main()
