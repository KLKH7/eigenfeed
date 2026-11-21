"""Task 12: which structure matters, small friend circles or large communities?

Tasks 10 and 11 rewired the whole network, which destroys two things at once:

  - triangles: two friends of the same account are friends themselves,
  - communities: large groups with many friendships inside and few between.

Here we destroy them one at a time. First we split the accounts into communities
(Louvain method, fixed seed). Then we apply degree-preserving swaps
(a-b, c-d  ->  a-d, c-b) of three kinds:

  within   both friendships lie inside the same community. Every account keeps
           its friends-inside and friends-outside counts, so the communities
           stay exactly as large and as separate as before, but who is friends
           with whom inside each community becomes random.
  between  both friendships cross between communities, and so do the new ones.
           The inside of every community is untouched; only which communities
           the cross-links join becomes random.
  full     any two friendships (as in task 10). Destroys both.

Reading the result: whatever gap is left after "within" rewiring is caused by
the communities alone; whatever "within" removes was caused by structure
inside them (triangles, and any smaller groups Louvain did not separate).

In all three every account keeps its number of friends, so the top-20% set, r
and the shortcut p[alpha r + (1 - alpha)] never change. A swap that would cut
the network into two pieces is skipped, so every network stays connected.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

from scripts import task10_rewiring
from src import networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

GRAPHS = {"snap": networks.snap_graph, "lastfm": networks.lastfm_graph}
MODES = ["within", "between", "full"]
SWAPS_PER_EDGE = 3.0          # per friendship of the kind being swapped; enough to mix fully
SEEDS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
COMMUNITY_SEED = 1


def find_communities(graph):
    """Louvain communities as a list of sets, and a dict account -> community number."""
    communities = nx.community.louvain_communities(graph, seed=COMMUNITY_SEED)
    community_of = {}
    for number, members in enumerate(communities):
        for account in members:
            community_of[account] = number
    return communities, community_of


def swappable_edges(graph, community_of, mode):
    """The friendships that swaps of this mode are allowed to pick."""
    edges = []
    for a, b in graph.edges():
        same = community_of[a] == community_of[b]
        if mode == "full" or (mode == "within" and same) or (mode == "between" and not same):
            edges.append((a, b))
    return edges


def swap_allowed(graph, community_of, mode, a, b, c, d):
    """May we replace a-b and c-d by a-d and c-b?"""
    if len({a, b, c, d}) < 4:
        return False                                   # the two friendships share an account
    if graph.has_edge(a, d) or graph.has_edge(c, b):
        return False                                   # the new friendship already exists
    if mode == "within":
        return community_of[a] == community_of[c]      # all four in one community
    if mode == "between":
        return community_of[a] != community_of[d] and community_of[c] != community_of[b]
    return True


def restricted_rewiring(graph, community_of, mode, seed):
    """Apply SWAPS_PER_EDGE * (number of swappable friendships) swaps of the given mode."""
    rng = np.random.default_rng(seed)
    edges = swappable_edges(graph, community_of, mode)
    n_swaps = int(SWAPS_PER_EDGE * len(edges))
    done = 0
    for _ in range(100 * n_swaps):                     # upper limit on the number of tries
        if done == n_swaps:
            break
        i, j = rng.integers(len(edges), size=2)
        a, b = edges[i]
        c, d = edges[j]
        if rng.random() < 0.5:
            c, d = d, c                                # try both ways of pairing the ends
        if not swap_allowed(graph, community_of, mode, a, b, c, d):
            continue
        graph.remove_edges_from([(a, b), (c, d)])
        graph.add_edges_from([(a, d), (c, b)])
        # The network is still in one piece exactly when the two friendships we
        # removed can each be replaced by some other route.
        if nx.has_path(graph, a, b) and nx.has_path(graph, c, d):
            edges[i], edges[j] = (a, d), (c, b)
            done += 1
        else:
            graph.remove_edges_from([(a, d), (c, b)])  # undo
            graph.add_edges_from([(a, b), (c, d)])
    assert done == n_swaps, f"only {done} of {n_swaps} swaps succeeded"
    return graph


def community_facts(name, graph, communities, community_of):
    inside = sum(community_of[a] == community_of[b] for a, b in graph.edges())
    sizes = sorted((len(members) for members in communities), reverse=True)
    return {
        "network": name,
        "communities": len(communities),
        "largest_community": sizes[0],
        "smallest_community": sizes[-1],
        "modularity": nx.community.modularity(graph, communities),
        "friendships_inside": inside,
        "friendships_between": graph.number_of_edges() - inside,
        "share_inside": inside / graph.number_of_edges(),
    }


def measure(name, mode, seed, communities, community_of):
    """Rewire one copy of the network and measure it. mode = 'original' means no rewiring."""
    graph = GRAPHS[name]()
    if mode != "original":
        restricted_rewiring(graph, community_of, mode, seed)
    rows = task10_rewiring.measure_graph(graph, SWAPS_PER_EDGE, seed)
    for row in rows:
        row.update({"network": name, "mode": mode,
                    "modularity": nx.community.modularity(graph, communities)})
    return rows


def summarise(table):
    """Mean and standard deviation over seeds, one row per (network, mode, alpha)."""
    columns = ["average_clustering", "modularity", "second_eigenvalue_modulus", "exact_share",
               "approx_share", "error", "local_majority_share"]
    grouped = table.groupby(["network", "mode", "alpha"], sort=False)[columns]
    mean = grouped.mean().add_suffix("_mean")
    sd = grouped.std(ddof=0).add_suffix("_sd")
    counts = grouped.size().rename("n_seeds")
    return pd.concat([counts, mean, sd], axis=1).reset_index()


def make_figure(summary):
    """Shortcut's error (alpha = 0.85) for the original network and each kind of rewiring."""
    modes = ["original"] + MODES
    labels = ["original", "within\n(random inside,\ncommunities kept)",
              "between\n(cross-links\nrandom)", "full\n(both gone)"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    for ax, name in zip(axes, GRAPHS):
        part = summary[(summary["network"] == name) & (summary["alpha"] == 0.85)].set_index("mode")
        ax.bar(labels, 100 * part.loc[modes, "error_mean"],
               yerr=100 * part.loc[modes, "error_sd"], capsize=4,
               color=["gray", "tab:blue", "tab:orange", "tab:green"])
        ax.set_ylabel("shortcut - exact share (percentage points)")
        ax.set_title(networks.NETWORK_LABELS[name])
        ax.tick_params(axis="x", labelsize=8)
        ax.grid(alpha=0.3, axis="y")
    fig.suptitle(f"Which structure causes the gap? alpha = 0.85, mean ± 1 sd over {len(SEEDS)} seeds")
    fig.savefig(FIGURES / "which_structure.png", dpi=200)
    plt.close(fig)


def main():
    pd.set_option("display.width", 250)
    facts, rows = [], []
    for name in GRAPHS:
        graph = GRAPHS[name]()
        communities, community_of = find_communities(graph)
        facts.append(community_facts(name, graph, communities, community_of))
        rows.extend(measure(name, "original", 0, communities, community_of))
        for mode in MODES:
            for seed in SEEDS:
                rows.extend(measure(name, mode, seed, communities, community_of))
            print(f"done: {name} {mode}", flush=True)

    facts = pd.DataFrame(facts)
    table = pd.DataFrame(rows)
    summary = summarise(table)
    facts.to_csv(RESULTS / "which_structure_communities.csv", index=False)
    table.to_csv(RESULTS / "which_structure.csv", index=False)
    summary.to_csv(RESULTS / "which_structure_summary.csv", index=False)
    make_figure(summary)

    print(facts.round(4).to_string(index=False), "\n")
    shown = ["network", "mode", "n_seeds", "average_clustering_mean", "modularity_mean",
             "second_eigenvalue_modulus_mean", "second_eigenvalue_modulus_sd",
             "exact_share_mean", "exact_share_sd", "error_mean", "error_sd",
             "local_majority_share_mean"]
    print(summary[summary["alpha"] == 0.85][shown].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
