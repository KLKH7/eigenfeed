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

Rewiring is random, so every amount of rewiring is repeated for several seeds
and we report the mean and standard deviation.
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
SEEDS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]


def rewired_snap(swap_fraction, seed):
    """SNAP after swap_fraction * (number of edges) degree-preserving swaps."""
    graph = networks.snap_graph()
    n_swaps = int(swap_fraction * graph.number_of_edges())
    if n_swaps > 0:
        nx.double_edge_swap(graph, nswap=n_swaps, max_tries=100 * n_swaps, seed=seed)
    assert nx.is_connected(graph), f"seed {seed} disconnected the network; remove it from SEEDS"
    return graph


def measure(swap_fraction, seed):
    return measure_graph(rewired_snap(swap_fraction, seed), swap_fraction, seed)


def measure_graph(graph, swap_fraction, seed):
    """All the quantities we track, for one (already rewired) network."""
    A, deg = networks.adjacency_and_degrees(graph, nodelist=sorted(graph.nodes()))
    n = deg.size
    order = measures.connectedness_order(deg)
    holders = order[:int(VIEW_FRACTION * n)]
    p = holders.size / n
    r = measures.degree_ratio(deg, holders)
    lambda_2, lambda_min = model.extreme_feed_eigenvalues(A, deg, BETA)
    clustering = nx.average_clustering(graph)

    rows = []
    for alpha in ALPHAS:
        pi = model.stationary(A, deg, BETA, alpha)
        exact = measures.apparent_share(pi, holders)
        approx = measures.approximate_share(p, r, alpha)
        rows.append({
            "swap_fraction": swap_fraction,
            "seed": seed,
            "alpha": alpha,
            "average_clustering": clustering,
            "second_eigenvalue_modulus": model.second_eigenvalue_modulus(lambda_2, lambda_min),
            "r": r,
            "exact_share": exact,
            "approx_share": approx,
            "error": approx - exact,
            "p_star": measures.p_star(pi, order),
            "local_majority_share": measures.local_majority_share(A, deg, holders),
        })
    return rows


def summarise(table):
    """Mean and standard deviation over seeds, one row per (swap_fraction, alpha)."""
    columns = ["average_clustering", "second_eigenvalue_modulus", "exact_share",
               "approx_share", "error", "p_star", "local_majority_share"]
    grouped = table.groupby(["swap_fraction", "alpha"])[columns]
    mean = grouped.mean().add_suffix("_mean")
    sd = grouped.std(ddof=0).add_suffix("_sd")
    counts = grouped.size().rename("n_seeds")
    return pd.concat([counts, mean, sd], axis=1).reset_index()


def log_x(swap_fractions):
    """Put the original network (0 swaps) at 0.001 so it fits on a log axis."""
    return swap_fractions.replace(0.0, 0.001)


def make_figure(summary):
    """Lines are means over seeds; shaded bands are plus or minus one standard deviation."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    colors = {0.95: "tab:purple", 0.85: "tab:blue", 0.5: "tab:green"}
    one_alpha = summary[summary["alpha"] == 0.85]

    # Panel 1: the circles dissolve. Clustering and spectral gap against number of swaps.
    ax = axes[0]
    x = log_x(one_alpha["swap_fraction"])
    gap = 1 - one_alpha["second_eigenvalue_modulus_mean"]
    for values, sd, marker, label in [
            (one_alpha["average_clustering_mean"], one_alpha["average_clustering_sd"], "o-", "average clustering"),
            (gap, one_alpha["second_eigenvalue_modulus_sd"], "s-", "spectral gap 1 - |lambda_2|")]:
        line, = ax.semilogx(x, values, marker, label=label)
        ax.fill_between(x, values - sd, values + sd, color=line.get_color(), alpha=0.25)
    ax.set_xlabel("swaps per friendship (leftmost point = original SNAP)")
    ax.set_title("Rewiring dissolves the friend circles")
    ax.legend(frameon=False)
    ax.grid(alpha=0.3)

    # Panel 2: apparent share rises to the approximation as the network mixes faster.
    ax = axes[1]
    for alpha in ALPHAS:
        part = summary[summary["alpha"] == alpha]
        x = log_x(part["swap_fraction"])
        mean, sd = part["exact_share_mean"], part["exact_share_sd"]
        ax.semilogx(x, mean, "o-", color=colors[alpha], label=f"exact, alpha = {alpha}")
        ax.fill_between(x, mean - sd, mean + sd, color=colors[alpha], alpha=0.25)
        ax.axhline(part["approx_share_mean"].iloc[0], color=colors[alpha], linestyle=":", linewidth=1)
    ax.set_xlabel("swaps per friendship")
    ax.set_ylabel("apparent share of the top-20% view")
    ax.set_title("Same degrees, different share (dotted = approximation)")
    ax.yaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f}%")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3)

    # Panel 3: error against spectral gap, one small dot per seed and a line through the means.
    ax = axes[2]
    for alpha in ALPHAS:
        part = summary[summary["alpha"] == alpha]
        ax.loglog(1 - part["second_eigenvalue_modulus_mean"], part["error_mean"].abs(), "o-",
                  color=colors[alpha], label=f"alpha = {alpha}")
    ax.set_xlabel("spectral gap 1 - |lambda_2|")
    ax.set_ylabel("|approximation - exact|  (mean over seeds)")
    ax.set_title("Approximation error against mixing speed")
    ax.legend(frameon=False)
    ax.grid(alpha=0.3)

    fig.suptitle(f"Degree-preserving rewiring of SNAP: mean ± 1 sd over {len(SEEDS)} seeds")
    fig.savefig(FIGURES / "rewiring.png", dpi=200)
    plt.close(fig)


def main():
    rows = []
    for swap_fraction in SWAP_FRACTIONS:
        # With 0 swaps every seed gives the original network, so one run is enough.
        seeds = SEEDS[:1] if swap_fraction == 0 else SEEDS
        for seed in seeds:
            rows.extend(measure(swap_fraction, seed))
        print(f"done: {swap_fraction} swaps per friendship", flush=True)
    table = pd.DataFrame(rows)
    summary = summarise(table)
    table.to_csv(RESULTS / "rewiring.csv", index=False)
    summary.to_csv(RESULTS / "rewiring_summary.csv", index=False)
    make_figure(summary)
    pd.set_option("display.width", 250)
    shown = ["swap_fraction", "n_seeds", "average_clustering_mean", "second_eigenvalue_modulus_mean",
             "second_eigenvalue_modulus_sd", "exact_share_mean", "exact_share_sd", "error_mean",
             "p_star_mean", "p_star_sd", "local_majority_share_mean", "local_majority_share_sd"]
    print(summary[summary["alpha"] == 0.85][shown].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
