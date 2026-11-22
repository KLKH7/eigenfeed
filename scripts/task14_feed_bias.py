"""Task 14: does the explanation survive a biased feed (beta > 0)?

Tasks 6 to 13 explained the gap between the shortcut and the exact share for a
neutral feed (beta = 0). The main comparison, though, varies the feed bias beta
together with the random exposure 1 - alpha. Here we repeat the explanation for
beta > 0, where the feed shows friend j with probability proportional to d_j^beta.

One thing changes. The shortcut is p[alpha r + (1 - alpha)] with
    p r = share of the view at alpha = 1 = sum of pi1 over the holders,
    pi1_i proportional to w_i s_i,   w_i = d_i^beta,   s_i = sum of w over i's friends.
At beta = 0 this is just d_i, so it depends only on the degrees. For beta > 0 it
also depends on the degrees of each account's friends. So rewiring that keeps
every degree still keeps the top-20% set, but it can now move the shortcut
itself. We therefore report three numbers for every network: the alpha = 1 share,
the exact share, and the gap between shortcut and exact.

Part A: the gap, the second eigenvalue and the eigenvalue ranges it comes from,
        for each beta, on the three networks.
Part B: rewiring (inside communities only, and everywhere, as in task 12) on the
        two real networks, measured at each beta.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from scripts import task9_spectral_error, task12_which_structure
from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

NAMES = ["snap", "lastfm", "simulated"]
BETAS = [0.0, 0.25, 0.5, 0.75, 1.0]
ALPHAS = [0.95, 0.85, 0.5]
VIEW_FRACTION = 0.2

REWIRING_BETAS = [0.0, 0.5, 1.0]
REWIRING_MODES = ["within", "full"]
SEEDS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]


def top_holders(deg):
    return measures.connectedness_order(deg)[:int(VIEW_FRACTION * deg.size)]


def shares(A, deg, beta, alpha, holders):
    """(alpha = 1 share, exact share, shortcut) for one network, beta and alpha."""
    p = holders.size / deg.size
    limit = measures.apparent_share(model.stationary_exact(A, deg, beta), holders)   # = p r
    exact = measures.apparent_share(model.stationary(A, deg, beta, alpha), holders)
    shortcut = measures.approximate_share(p, limit / p, alpha)
    return limit, exact, shortcut


# ------------------------------------------------------------------ part A

def spectral_tables(name):
    """Gap and its eigenvalue breakdown for every beta, from the full spectrum."""
    A, deg = networks.load_network(name)
    holders = top_holders(deg)
    gap_rows, band_rows = [], []
    for beta in BETAS:
        eigenvalues, weights = model.spectral_weights(A, deg, beta, holders)
        slem = max(abs(eigenvalues[1]), abs(eigenvalues[-1]))
        for alpha in ALPHAS:
            limit, exact, shortcut = shares(A, deg, beta, alpha, holders)
            terms = task9_spectral_error.error_terms(eigenvalues, weights, alpha)
            gap_rows.append({
                "network": name, "beta": beta, "alpha": alpha,
                "second_eigenvalue_modulus": slem,
                "share_at_alpha_1": limit,
                "exact_share": exact,
                "exact_share_spectral": model.share_from_spectrum(eigenvalues, weights, alpha),
                "shortcut": shortcut,
                "error": shortcut - exact,
                "error_spectral": terms.sum(),
            })
            for low, high in task9_spectral_error.BANDS:
                in_band = (eigenvalues[1:] > low) & (eigenvalues[1:] <= high)
                band_rows.append({"network": name, "beta": beta, "alpha": alpha,
                                  "lambda_low": low, "lambda_high": high,
                                  "eigenvalues_in_band": int(in_band.sum()),
                                  "error_contribution": terms[in_band].sum()})
    return pd.DataFrame(gap_rows), pd.DataFrame(band_rows)


# ------------------------------------------------------------------ part B

def measure_graph(name, mode, seed, graph):
    """One row per (beta, alpha) for one (possibly rewired) network."""
    A, deg = networks.adjacency_and_degrees(graph, nodelist=sorted(graph.nodes()))
    holders = top_holders(deg)
    rows = []
    for beta in REWIRING_BETAS:
        lambda_2, lambda_min = model.extreme_feed_eigenvalues(A, deg, beta)
        for alpha in ALPHAS:
            limit, exact, shortcut = shares(A, deg, beta, alpha, holders)
            rows.append({
                "network": name, "mode": mode, "seed": seed, "beta": beta, "alpha": alpha,
                "second_eigenvalue_modulus": model.second_eigenvalue_modulus(lambda_2, lambda_min),
                "share_at_alpha_1": limit, "exact_share": exact,
                "shortcut": shortcut, "error": shortcut - exact,
            })
    return rows


def rewiring_table(name):
    load = task12_which_structure.GRAPHS[name]
    _, community_of = task12_which_structure.find_communities(load())
    rows = measure_graph(name, "original", 0, load())
    for mode in REWIRING_MODES:
        for seed in SEEDS:
            graph = task12_which_structure.restricted_rewiring(load(), community_of, mode, seed)
            rows.extend(measure_graph(name, mode, seed, graph))
        print(f"done: {name} {mode}", flush=True)
    return pd.DataFrame(rows)


def summarise(table):
    """Mean and standard deviation over seeds."""
    columns = ["second_eigenvalue_modulus", "share_at_alpha_1", "exact_share", "shortcut", "error"]
    grouped = table.groupby(["network", "mode", "beta", "alpha"], sort=False)[columns]
    mean = grouped.mean().add_suffix("_mean")
    sd = grouped.std(ddof=0).add_suffix("_sd")
    counts = grouped.size().rename("n_seeds")
    return pd.concat([counts, mean, sd], axis=1).reset_index()


# ------------------------------------------------------------------ figure

def make_figure(gaps, summary):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    colors = {"snap": "tab:blue", "lastfm": "tab:red", "simulated": "tab:orange"}

    # Panel 1: the gap against the feed bias, alpha = 0.85.
    ax = axes[0]
    for name in NAMES:
        part = gaps[(gaps["network"] == name) & (gaps["alpha"] == 0.85)]
        ax.plot(part["beta"], 100 * part["error"], "o-", color=colors[name],
                label=networks.NETWORK_LABELS[name])
    ax.set_xlabel("feed bias beta")
    ax.set_ylabel("shortcut - exact share (percentage points)")
    ax.set_title("The gap against feed bias (alpha = 0.85)")
    ax.legend(frameon=False)
    ax.grid(alpha=0.3)

    # Panels 2-3: the gap before and after rewiring, for each beta.
    modes = ["original"] + REWIRING_MODES
    labels = {"original": "real network", "within": "rewired inside communities",
              "full": "rewired everywhere"}
    mode_colors = {"original": "gray", "within": "tab:blue", "full": "tab:green"}
    width = 0.25
    for ax, name in zip(axes[1:], ["snap", "lastfm"]):
        part = summary[(summary["network"] == name) & (summary["alpha"] == 0.85)]
        for k, mode in enumerate(modes):
            rows = part[part["mode"] == mode]
            x = np.arange(len(REWIRING_BETAS)) + (k - 1) * width
            ax.bar(x, 100 * rows["error_mean"], width, yerr=100 * rows["error_sd"],
                   capsize=3, color=mode_colors[mode], label=labels[mode])
        ax.set_xticks(np.arange(len(REWIRING_BETAS)), [f"beta = {b}" for b in REWIRING_BETAS])
        ax.axhline(0, color="black", linewidth=0.8)
        ax.set_ylabel("shortcut - exact share (percentage points)")
        ax.set_title(f"{networks.NETWORK_LABELS[name]}: gap after rewiring (alpha = 0.85)")
        # Legend below the plot so that it never covers the bars.
        ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.08))
        ax.grid(alpha=0.3, axis="y")

    fig.savefig(FIGURES / "feed_bias.png", dpi=200)
    plt.close(fig)


def main():
    pd.set_option("display.width", 250)
    gap_parts, band_parts = [], []
    for name in NAMES:
        gaps, bands = spectral_tables(name)
        gap_parts.append(gaps)
        band_parts.append(bands)
        print(f"done: spectrum of {name}", flush=True)
    gaps = pd.concat(gap_parts)
    bands = pd.concat(band_parts)
    gaps.to_csv(RESULTS / "feed_bias_gap.csv", index=False)
    bands.to_csv(RESULTS / "feed_bias_bands.csv", index=False)

    rewiring = pd.concat([rewiring_table(name) for name in ["snap", "lastfm"]])
    summary = summarise(rewiring)
    rewiring.to_csv(RESULTS / "feed_bias_rewiring.csv", index=False)
    summary.to_csv(RESULTS / "feed_bias_rewiring_summary.csv", index=False)
    make_figure(gaps, summary)

    print(gaps[gaps["alpha"] == 0.85].round(5).to_string(index=False), "\n")
    wide = bands[bands["alpha"] == 0.85].copy()
    wide["range"] = "(" + wide["lambda_low"].astype(str) + ", " + wide["lambda_high"].astype(str) + "]"
    print((100 * wide.pivot_table(index=["network", "beta"], columns="range",
                                  values="error_contribution", sort=False)).round(2), "\n")
    print(summary[summary["alpha"] == 0.85].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
