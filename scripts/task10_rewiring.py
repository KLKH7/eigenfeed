"""Task 10: is it the friend circles or the degrees? A rewiring experiment.

SNAP and the simulated network differ in two ways at once: their degree
sequences and their friend circles. To separate the two we take SNAP and apply
random "double edge swaps": pick friendships a-b and c-d and replace them by
a-d and c-b. Every account keeps exactly its number of friends, so

    - the degree ranking, the top-20% set and r are unchanged,
    - the alpha = 1 apparent share (p r) is unchanged,
    - the approximation p [alpha r + (1 - alpha)] is unchanged,

and the only thing that changes is who is connected to whom. Swapping more and
more edges dissolves the friend circles step by step.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

# Number of swaps as a fraction of the number of friendships (0 = original SNAP).
SWAP_FRACTIONS = [0.0, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
ALPHAS = [0.95, 0.85, 0.5]
BETA = 0.0
VIEW_FRACTION = 0.2
SEED = 7


def rewired_snap(swap_fraction):
    """SNAP after swap_fraction * (number of edges) degree-preserving swaps."""
    graph = networks.snap_graph()
    n_swaps = int(swap_fraction * graph.number_of_edges())
    if n_swaps > 0:
        nx.double_edge_swap(graph, nswap=n_swaps, max_tries=100 * n_swaps, seed=SEED)
    assert nx.is_connected(graph), "rewiring disconnected the network; change SEED"
    return graph


def measure(swap_fraction):
    graph = rewired_snap(swap_fraction)
    A, deg = networks.adjacency_and_degrees(graph, nodelist=sorted(graph.nodes()))
    n = deg.size
    order = measures.connectedness_order(deg)
    holders = order[:int(VIEW_FRACTION * n)]
    p = holders.size / n
    r = measures.degree_ratio(deg, holders)
    lambda_2, lambda_min = model.extreme_feed_eigenvalues(A, deg, BETA)

    rows = []
    for alpha in ALPHAS:
        pi = model.stationary(A, deg, BETA, alpha)
        exact = measures.apparent_share(pi, holders)
        approx = measures.approximate_share(p, r, alpha)
        rows.append({
            "swap_fraction": swap_fraction,
            "alpha": alpha,
            "average_clustering": nx.average_clustering(graph),
            "second_eigenvalue_modulus": model.second_eigenvalue_modulus(lambda_2, lambda_min),
            "r": r,
            "exact_share": exact,
            "approx_share": approx,
            "error": approx - exact,
            "p_star": measures.p_star(pi, order),
            "local_majority_share": measures.local_majority_share(A, deg, holders),
        })
    return rows


def make_figure(table):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    colors = {0.95: "tab:purple", 0.85: "tab:blue", 0.5: "tab:green"}
    one_alpha = table[table["alpha"] == 0.85]

    # Panel 1: the circles dissolve. Clustering and spectral gap against number of swaps.
    ax = axes[0]
    x = one_alpha["swap_fraction"].replace(0.0, 0.001)      # so that 0 fits on a log axis
    ax.semilogx(x, one_alpha["average_clustering"], "o-", label="average clustering")
    ax.semilogx(x, 1 - one_alpha["second_eigenvalue_modulus"], "s-", label="spectral gap 1 - |lambda_2|")
    ax.set_xlabel("swaps per friendship (leftmost point = original SNAP)")
    ax.set_title("Rewiring dissolves the friend circles")
    ax.legend(frameon=False)
    ax.grid(alpha=0.3)

    # Panel 2: apparent share rises to the approximation as the network mixes faster.
    ax = axes[1]
    for alpha in ALPHAS:
        part = table[table["alpha"] == alpha]
        x = part["swap_fraction"].replace(0.0, 0.001)
        ax.semilogx(x, part["exact_share"], "o-", color=colors[alpha], label=f"exact, alpha = {alpha}")
        ax.axhline(part["approx_share"].iloc[0], color=colors[alpha], linestyle=":", linewidth=1)
    ax.set_xlabel("swaps per friendship")
    ax.set_ylabel("apparent share of the top-20% view")
    ax.set_title("Same degrees, different share (dotted = approximation)")
    ax.yaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f}%")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3)

    # Panel 3: the curve task 6 could not draw. Error against spectral gap.
    ax = axes[2]
    for alpha in ALPHAS:
        part = table[table["alpha"] == alpha]
        ax.loglog(1 - part["second_eigenvalue_modulus"], part["error"].abs(), "o-",
                  color=colors[alpha], label=f"alpha = {alpha}")
    ax.set_xlabel("spectral gap 1 - |lambda_2|")
    ax.set_ylabel("|approximation - exact|")
    ax.set_title("Approximation error against mixing speed")
    ax.legend(frameon=False)
    ax.grid(alpha=0.3)

    fig.savefig(FIGURES / "rewiring.png", dpi=200)
    plt.close(fig)


def main():
    rows = []
    for swap_fraction in SWAP_FRACTIONS:
        rows.extend(measure(swap_fraction))
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "rewiring.csv", index=False)
    make_figure(table)
    pd.set_option("display.width", 220)
    print(table[table["alpha"] == 0.85].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
