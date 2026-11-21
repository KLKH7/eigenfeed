"""Task 4: the main comparison on both networks, for every alpha and beta.

For each (network, alpha, beta) we compute
  - apparent share of a view held by the best-connected 20% of accounts
  - apparent share of a view held by a random 20% (mean and sd over 50 draws)
  - p* = smallest fraction of best-connected accounts whose apparent share passes 50%
The local friend-majority measure depends only on the network (not on alpha or
beta), so it goes in its own small table.
"""

import matplotlib
matplotlib.use("Agg")   # draw straight to files, no window needed
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

ALPHAS = [1.0, 0.95, 0.85, 0.7, 0.5]
BETAS = [0.0, 0.25, 0.5, 0.75, 1.0]
VIEW_FRACTION = 0.2
N_DRAWS = 50
RANDOM_SEED = 2            # the same 50 random views are reused for every alpha and beta
LOCAL_FRACTIONS = [0.1, 0.2, 0.3]


def comparison_table(name):
    """One row per (alpha, beta) for the network called name."""
    A, deg = networks.load_network(name)
    n = deg.size
    order = measures.connectedness_order(deg)
    n_holders = int(VIEW_FRACTION * n)
    top_holders = order[:n_holders]

    rows = []
    for alpha in ALPHAS:
        for beta in BETAS:
            pi = model.stationary(A, deg, beta, alpha)
            random_shares = measures.random_view_shares(pi, n_holders, N_DRAWS, RANDOM_SEED)
            rows.append({
                "network": name,
                "alpha": alpha,
                "beta": beta,
                "top20_share": measures.apparent_share(pi, top_holders),
                "random20_mean": random_shares.mean(),
                "random20_sd": random_shares.std(),
                "p_star": measures.p_star(pi, order),
            })
    return pd.DataFrame(rows)


def local_table(name):
    """Local friend-majority measure when the best-connected fraction p holds the view."""
    A, deg = networks.load_network(name)
    order = measures.connectedness_order(deg)
    rows = []
    for p in LOCAL_FRACTIONS:
        holders = order[:int(p * deg.size)]
        rows.append({"network": name, "p": p,
                     "local_majority_share": measures.local_majority_share(A, deg, holders)})
    return pd.DataFrame(rows)


def heatmap_figure(table, column, title, filename, colormap):
    """Two heatmaps side by side (one per network): rows = alpha, columns = beta."""
    low, high = table[column].min(), table[column].max()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
    for ax, name in zip(axes, networks.NETWORK_NAMES):
        grid = (table[table["network"] == name]
                .pivot(index="alpha", columns="beta", values=column)
                .loc[ALPHAS, BETAS])
        image = ax.imshow(grid.values, cmap=colormap, vmin=low, vmax=high)
        # Write the value in each cell, in a colour that stays readable.
        for i in range(len(ALPHAS)):
            for j in range(len(BETAS)):
                value = grid.values[i, j]
                dark_cell = (value - low) / (high - low) < 0.5
                ax.text(j, i, f"{100 * value:.1f}%", ha="center", va="center",
                        color="white" if dark_cell else "black", fontsize=9)
        ax.set_xticks(range(len(BETAS)), [str(b) for b in BETAS])
        ax.set_yticks(range(len(ALPHAS)), [str(a) for a in ALPHAS])
        ax.set_xlabel("beta (popularity boost)")
        ax.set_ylabel("alpha (1 - random exposure)")
        ax.set_title(networks.NETWORK_LABELS[name])
    fig.colorbar(image, ax=axes, shrink=0.85, format=lambda v, _: f"{100 * v:.0f}%")
    fig.suptitle(title)
    fig.savefig(FIGURES / filename, dpi=200)
    plt.close(fig)


def main():
    table = pd.concat([comparison_table(name) for name in networks.NETWORK_NAMES])
    table.to_csv(RESULTS / "main_comparison.csv", index=False)

    local = pd.concat([local_table(name) for name in networks.NETWORK_NAMES])
    local.to_csv(RESULTS / "local_majority.csv", index=False)

    heatmap_figure(table, "p_star",
                   "p*: smallest share of best-connected accounts whose view passes 50% apparent share",
                   "heatmap_p_star.png", "viridis")
    heatmap_figure(table, "top20_share",
                   "Apparent share of a view held by the best-connected 20% of accounts",
                   "heatmap_top20_share.png", "viridis")

    pd.set_option("display.width", 200)
    print(table.round(4).to_string(index=False))
    print()
    print(local.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
