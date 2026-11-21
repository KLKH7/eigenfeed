"""Task 5: views that are only partly tied to connectedness.

Each holder is the top-degree account for its position with probability q and a
random account otherwise. q = 1 is the "best-connected" view of task 4 and
q = 0 is the "random" view. See measures.mixed_order for the details.

For each q we draw 50 orderings and record, for several (alpha, beta):
  - the apparent share of the view held by the first 20% of the ordering
  - p*, the smallest fraction of the ordering whose apparent share passes 50%
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

QS = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
ALPHAS = [1.0, 0.85, 0.5]
BETAS = [0.0, 0.5, 1.0]
VIEW_FRACTION = 0.2
N_DRAWS = 50
SEED = 5

PLOT_ALPHA = 0.85     # the figure shows this alpha; the CSV has all of them


def partial_view_table(name):
    A, deg = networks.load_network(name)
    n = deg.size
    order = measures.connectedness_order(deg)
    n_holders = int(VIEW_FRACTION * n)
    settings = [(alpha, beta) for alpha in ALPHAS for beta in BETAS]
    pis = {setting: model.stationary(A, deg, setting[1], setting[0]) for setting in settings}

    rng = np.random.default_rng(SEED)
    rows = []
    for q in QS:
        # The orderings do not depend on alpha or beta, so each one is reused for all settings.
        orderings = [measures.mixed_order(order, q, rng) for _ in range(N_DRAWS)]
        for (alpha, beta), pi in pis.items():
            shares = [measures.apparent_share(pi, o[:n_holders]) for o in orderings]
            p_stars = [measures.p_star(pi, o) for o in orderings]
            rows.append({
                "network": name, "q": q, "alpha": alpha, "beta": beta,
                "share20_mean": np.mean(shares), "share20_sd": np.std(shares),
                "p_star_mean": np.mean(p_stars), "p_star_sd": np.std(p_stars),
            })
    return pd.DataFrame(rows)


def make_figure(table):
    """Top row: apparent share against q. Bottom row: p* against q. One column per network."""
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey="row",
                             constrained_layout=True)
    quantities = [("share20", "apparent share of the 20% view"), ("p_star", "p*")]
    for column, name in enumerate(networks.NETWORK_NAMES):
        for row, (quantity, label) in enumerate(quantities):
            ax = axes[row, column]
            for beta in BETAS:
                part = table[(table["network"] == name) & (table["alpha"] == PLOT_ALPHA)
                             & (table["beta"] == beta)]
                mean = part[quantity + "_mean"].values
                sd = part[quantity + "_sd"].values
                line, = ax.plot(part["q"], mean, marker="o", markersize=4, label=f"beta = {beta}")
                ax.fill_between(part["q"], mean - sd, mean + sd, color=line.get_color(), alpha=0.2)
            reference = VIEW_FRACTION if quantity == "share20" else 0.5
            ax.axhline(reference, color="gray", linestyle=":", linewidth=1)
            ax.yaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f}%")
            ax.grid(alpha=0.3)
            if row == 0:
                ax.set_title(networks.NETWORK_LABELS[name])
            if row == 1:
                ax.set_xlabel("q (how strongly the view is tied to connectedness)")
            if column == 0:
                ax.set_ylabel(label)
    axes[0, 0].legend(frameon=False)
    fig.suptitle(f"Views partly tied to connectedness (alpha = {PLOT_ALPHA}, "
                 f"mean ± 1 sd over {N_DRAWS} draws; dotted = no distortion)")
    fig.savefig(FIGURES / "partial_views.png", dpi=200)
    plt.close(fig)


def main():
    table = pd.concat([partial_view_table(name) for name in networks.NETWORK_NAMES])
    table.to_csv(RESULTS / "partial_views.csv", index=False)
    make_figure(table)
    shown = table[(table["alpha"] == PLOT_ALPHA) & (table["beta"] == 0.5)]
    print(shown.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
