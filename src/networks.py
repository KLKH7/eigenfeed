"""Build the friendship networks used in the project.

Every function returns the same two things:
    A    sparse symmetric adjacency matrix (A[i, j] = 1 if i and j are friends)
    deg  vector of degrees, deg[i] = number of friends of account i
"""

import zipfile
from pathlib import Path

import networkx as nx
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
SNAP_FILE = REPO_ROOT / "data" / "raw" / "facebook_combined.txt.gz"

# Published size of the SNAP ego-Facebook network.
SNAP_NODES = 4039
SNAP_EDGES = 88234

# A second real network: SNAP LastFM Asia (mutual-follower friendships between
# users of the music site Last.fm). Published size below.
LASTFM_FILE = REPO_ROOT / "data" / "raw" / "lastfm_asia.zip"
LASTFM_EDGES_IN_ZIP = "lasftm_asia/lastfm_asia_edges.csv"   # the folder name is misspelt in the archive
LASTFM_NODES = 7624
LASTFM_EDGES = 27806

# The simulated network of the project update: Barabasi-Albert, same number of accounts.
SIM_NODES = 4039
SIM_M = 22
SIM_SEED = 1


def adjacency_and_degrees(graph, nodelist=None):
    """Turn a networkx graph into (A, deg)."""
    A = nx.to_scipy_sparse_array(graph, nodelist=nodelist, format="csr", dtype=float)
    deg = np.asarray(A.sum(axis=1)).ravel()
    return A, deg


def snap_graph(path=SNAP_FILE):
    """Load the SNAP ego-Facebook edge list as an undirected networkx graph."""
    if not Path(path).exists():
        raise FileNotFoundError(
            f"{path} not found. Run:  python -m scripts.download_snap"
        )
    # Each line of the file is "u v", meaning accounts u and v are friends.
    return nx.read_edgelist(str(path), nodetype=int)


def lastfm_graph(path=LASTFM_FILE):
    """Load the SNAP LastFM Asia edge list as an undirected networkx graph."""
    if not Path(path).exists():
        raise FileNotFoundError(
            f"{path} not found. Run:  python -m scripts.download_snap"
        )
    graph = nx.Graph()
    # We read the one file we need straight out of the zip archive.
    with zipfile.ZipFile(path) as archive, archive.open(LASTFM_EDGES_IN_ZIP) as lines:
        next(lines)                                   # skip the header "node_1,node_2"
        for line in lines:
            u, v = line.decode().strip().split(",")
            graph.add_edge(int(u), int(v))
    return graph


def simulated_graph():
    """The preferential-attachment network used in the project update."""
    return nx.barabasi_albert_graph(SIM_NODES, SIM_M, seed=SIM_SEED)


def load_network(name):
    """Return (A, deg) for name = 'snap', 'lastfm' or 'simulated'."""
    if name == "snap":
        graph = snap_graph()
        # Sort the accounts so that row i of A is always account i.
        return adjacency_and_degrees(graph, nodelist=sorted(graph.nodes()))
    if name == "lastfm":
        graph = lastfm_graph()
        return adjacency_and_degrees(graph, nodelist=sorted(graph.nodes()))
    if name == "simulated":
        return adjacency_and_degrees(simulated_graph())
    raise ValueError(f"unknown network {name!r}")


def six_account_example():
    """The six-account example: friendships A-B, A-C, A-D, B-E, B-F."""
    names = list("ABCDEF")
    graph = nx.Graph()
    graph.add_nodes_from(names)
    graph.add_edges_from([("A", "B"), ("A", "C"), ("A", "D"), ("B", "E"), ("B", "F")])
    return adjacency_and_degrees(graph, nodelist=names)


NETWORK_NAMES = ["snap", "simulated"]
NETWORK_LABELS = {"snap": "SNAP Facebook", "simulated": "Simulated (BA)",
                  "lastfm": "SNAP LastFM Asia"}
# NETWORK_NAMES is the pair compared in tasks 3-9. The second real network
# ("lastfm") is analysed separately in task 11.
