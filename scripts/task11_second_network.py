"""Task 11: does the explanation hold on a second real network?

Everything so far used one real network (SNAP ego-Facebook). Here we repeat the
three layers of the argument on SNAP LastFM Asia, a friendship network between
7,624 users of the music site Last.fm:

  1. observation   the main alpha x beta comparison (same code as task 4)
  2. explanation   the eigenvalue formula for the approximation error (task 9)
  3. test          degree-preserving rewiring over several seeds (task 10)

One difference from task 10. LastFM is sparse (about 7 friends per account, many
accounts with a single friend), so plain random swaps would cut accounts off
from the rest of the network. We therefore use networkx's
connected_double_edge_swap, which does the same swaps but undoes any that would
disconnect the network.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

from scripts import task2_check_snap, task4_main_comparison, task9_spectral_error, task10_rewiring
from src import networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

NAME = "lastfm"
SWAP_FRACTIONS = [0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
SEEDS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]


def check_size(graph):
    """Confirm that the download matches the published size of the network."""
    assert graph.number_of_nodes() == networks.LASTFM_NODES, graph.number_of_nodes()
    assert graph.number_of_edges() == networks.LASTFM_EDGES, graph.number_of_edges()
    assert nx.is_connected(graph)
    print("LastFM confirmed: 7,624 nodes, 27,806 edges, undirected and connected.\n")


def rewired_lastfm(swap_fraction, seed):
    """LastFM after swap_fraction * (number of edges) degree-preserving swaps, kept connected."""
    graph = networks.lastfm_graph()
    n_swaps = int(swap_fraction * graph.number_of_edges())
    if n_swaps > 0:
        nx.connected_double_edge_swap(graph, nswap=n_swaps, seed=seed)
    return graph


def rewiring_table():
    rows = []
    for swap_fraction in SWAP_FRACTIONS:
        # With 0 swaps every seed gives the original network, so one run is enough.
        seeds = SEEDS[:1] if swap_fraction == 0 else SEEDS
        for seed in seeds:
            graph = rewired_lastfm(swap_fraction, seed)
            rows.extend(task10_rewiring.measure_graph(graph, swap_fraction, seed))
        print(f"done: {swap_fraction} swaps per friendship", flush=True)
    return pd.DataFrame(rows)


def make_figure(eigenvalues, weights, bands, rewiring_summary):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)

    # Panel 1: weight |a_j| that the top-20% view puts on each eigenvalue (j >= 2).
    ax = axes[0]
    ax.scatter(eigenvalues[1:], np.abs(weights[1:]), s=6, color="tab:red")
    ax.set_yscale("log")
    ax.set_ylim(1e-9, 1)
    ax.set_xlim(-1, 1.02)
    ax.set_xlabel("eigenvalue lambda_j of P")
    ax.set_ylabel("|a_j|  (weight of the top-20% view)")
    ax.set_title("Where the view sits in the spectrum")
    ax.grid(alpha=0.3)

    # Panel 2: which eigenvalues the approximation error comes from (alpha = 0.85).
    ax = axes[1]
    part = bands[bands["alpha"] == 0.85]
    labels = [f"({low}, {high}]\n{count} eig."
              for low, high, count in zip(part["lambda_low"], part["lambda_high"], part["eigenvalues_in_band"])]
    ax.bar(labels, 100 * part["error_contribution"], color="tab:red")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xlabel("eigenvalue range")
    ax.set_ylabel("contribution to the error (percentage points)")
    ax.set_title("Error of the shortcut by eigenvalue range (alpha = 0.85)")
    ax.tick_params(axis="x", labelsize=8)
    ax.grid(alpha=0.3, axis="y")

    # Panel 3: rewiring. Mean over seeds, band = plus or minus one standard deviation.
    ax = axes[2]
    colors = {0.95: "tab:purple", 0.85: "tab:blue", 0.5: "tab:green"}
    for alpha in task10_rewiring.ALPHAS:
        part = rewiring_summary[rewiring_summary["alpha"] == alpha]
        x = task10_rewiring.log_x(part["swap_fraction"])
        mean, sd = part["exact_share_mean"], part["exact_share_sd"]
        ax.semilogx(x, mean, "o-", color=colors[alpha], label=f"exact, alpha = {alpha}")
        ax.fill_between(x, mean - sd, mean + sd, color=colors[alpha], alpha=0.25)
        ax.axhline(part["approx_share_mean"].iloc[0], color=colors[alpha], linestyle=":", linewidth=1)
    ax.set_xlabel("swaps per friendship (leftmost point = original network)")
    ax.set_ylabel("apparent share of the top-20% view")
    ax.set_title(f"Rewiring, {len(SEEDS)} seeds (dotted = approximation)")
    ax.yaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f}%")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3)

    fig.suptitle(f"Second real network: {networks.NETWORK_LABELS[NAME]}")
    fig.savefig(FIGURES / "second_network.png", dpi=200)
    plt.close(fig)


def main():
    pd.set_option("display.width", 250)
    graph = networks.lastfm_graph()
    check_size(graph)

    # Basic facts, next to the two networks we already had.
    stats = pd.DataFrame([
        task2_check_snap.describe("snap", networks.snap_graph()),
        task2_check_snap.describe(NAME, graph),
        task2_check_snap.describe("simulated", networks.simulated_graph()),
    ])
    stats.to_csv(RESULTS / "second_network_stats.csv", index=False)
    print(stats.T.to_string(header=False), "\n")

    # Layer 1: the observation.
    comparison = task4_main_comparison.comparison_table(NAME)
    local = task4_main_comparison.local_table(NAME)
    comparison.to_csv(RESULTS / "second_network_comparison.csv", index=False)
    local.to_csv(RESULTS / "second_network_local_majority.csv", index=False)
    print(comparison[comparison["beta"] == 0].round(4).to_string(index=False), "\n")
    print(local.round(4).to_string(index=False), "\n")

    # Layer 2: the explanation.
    formula, bands, _, eigenvalues, weights = task9_spectral_error.analyse(NAME)
    formula.to_csv(RESULTS / "second_network_spectral_error.csv", index=False)
    bands.to_csv(RESULTS / "second_network_spectral_error_bands.csv", index=False)
    print(formula.round(5).to_string(index=False), "\n")
    print(bands[bands["alpha"] == 0.85].round(5).to_string(index=False), "\n")
    print("largest eigenvalues after 1:", np.round(eigenvalues[1:9], 4), "\n")

    # Layer 3: the test.
    rewiring = rewiring_table()
    summary = task10_rewiring.summarise(rewiring)
    rewiring.to_csv(RESULTS / "second_network_rewiring.csv", index=False)
    summary.to_csv(RESULTS / "second_network_rewiring_summary.csv", index=False)
    shown = ["swap_fraction", "n_seeds", "average_clustering_mean", "second_eigenvalue_modulus_mean",
             "second_eigenvalue_modulus_sd", "exact_share_mean", "exact_share_sd", "error_mean",
             "local_majority_share_mean", "local_majority_share_sd"]
    print(summary[summary["alpha"] == 0.85][shown].round(4).to_string(index=False))

    make_figure(eigenvalues, weights, bands, summary)


if __name__ == "__main__":
    main()
