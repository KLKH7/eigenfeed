"""Task 7: how fast does power iteration converge?

We plot the L1 error ||x_k - pi||_1 against k for several alphas (beta = 0,
uniform start), with three reference lines:
    alpha^k                 the guaranteed rate from random exposure alone
    |lambda_2|^k            the rate of the feed alone (alpha = 1)
    (alpha |lambda_2|)^k    the true asymptotic rate: the eigenvalues of G are
                            1 and alpha * (the other eigenvalues of P)
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

ALPHAS = [1.0, 0.95, 0.85, 0.7, 0.5]
BETA = 0.0
N_STEPS = 150
FLOOR = 1e-14     # below this the error is just rounding


def convergence_table(name):
    A, deg = networks.load_network(name)
    P = model.feed_matrix(A, deg, BETA)
    lambda_2, lambda_min = model.extreme_feed_eigenvalues(A, deg, BETA)
    slem = model.second_eigenvalue_modulus(lambda_2, lambda_min)
    k = np.arange(N_STEPS + 1)
    parts = []
    for alpha in ALPHAS:
        pi = model.stationary(A, deg, BETA, alpha)
        parts.append(pd.DataFrame({
            "network": name, "alpha": alpha, "k": k,
            "L1_error": model.power_iteration_errors(P, alpha, pi, N_STEPS),
            "alpha_to_k": alpha ** k,
            "slem_to_k": slem ** k,
            "alpha_slem_to_k": (alpha * slem) ** k,
        }))
    return pd.concat(parts), slem


def make_figure(table, slems):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True, constrained_layout=True)
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(ALPHAS)))
    for ax, name in zip(axes, networks.NETWORK_NAMES):
        for alpha, color in zip(ALPHAS, colors):
            part = table[(table["network"] == name) & (table["alpha"] == alpha)]
            ax.semilogy(part["k"], part["L1_error"], color=color, linewidth=2, label=f"error, alpha = {alpha}")
            if alpha < 1:
                ax.semilogy(part["k"], part["alpha_to_k"], color=color, linestyle=":", linewidth=1)
        slem = slems[name]
        k = np.arange(N_STEPS + 1)
        ax.semilogy(k, slem ** k, color="black", linestyle="--", linewidth=1,
                    label=f"|lambda_2|^k, |lambda_2| = {slem:.4f}")
        ax.plot([], [], color="gray", linestyle=":", label="alpha^k (same colour as its alpha)")
        ax.set_ylim(FLOOR, 4)
        ax.set_xlabel("k (number of steps)")
        ax.set_title(networks.NETWORK_LABELS[name])
        ax.grid(alpha=0.3)
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("L1 error of power iteration")
    fig.suptitle("Power-iteration convergence (beta = 0, uniform start)")
    fig.savefig(FIGURES / "convergence.png", dpi=200)
    plt.close(fig)


def main():
    parts, slems = [], {}
    for name in networks.NETWORK_NAMES:
        table, slems[name] = convergence_table(name)
        parts.append(table)
    table = pd.concat(parts)
    table.to_csv(RESULTS / "convergence.csv", index=False)
    make_figure(table, slems)

    # Summary: number of steps to reach an L1 error of 1e-6, and the measured rate.
    print("steps needed for L1 error < 1e-6 (blank = not reached in", N_STEPS, "steps)")
    for name in networks.NETWORK_NAMES:
        for alpha in ALPHAS:
            part = table[(table["network"] == name) & (table["alpha"] == alpha)]
            reached = part[part["L1_error"] < 1e-6]["k"]
            steps = int(reached.iloc[0]) if len(reached) else ""
            errors = part["L1_error"].values
            usable = errors[20:41]                     # measure the rate on steps 20..40
            rate = (usable[-1] / usable[0]) ** (1 / 20) if usable[-1] > FLOOR else float("nan")
            print(f"  {name:10s} alpha={alpha:<4} steps={steps!s:>4}  measured rate {rate:.4f}  "
                  f"alpha*|lambda_2| = {alpha * slems[name]:.4f}")


if __name__ == "__main__":
    main()
