"""Task 6: how good is the approximation p [alpha r + (1 - alpha)]?

Where the approximation comes from. Write u for the uniform distribution. Then

    pi = (1 - alpha) * sum_{k >= 0} alpha^k  u P^k ,

i.e. the walker's position is "k feed steps after its last random jump", and k
feed steps happen with probability (1 - alpha) alpha^k. For a view S held by a
fraction p of accounts, (u P^0)(S) = p. The approximation replaces (u P^k)(S) by
its limit p r for EVERY k >= 1. So the error is small when u P^k reaches the
alpha = 1 stationary distribution within a step or two (fast mixing, small
|lambda_2|) and can be large when it takes many steps (|lambda_2| close to 1).

For beta = 0, r is the holders' mean degree / overall mean degree. For beta > 0
we use the natural extension r = (alpha = 1 apparent share) / p, which is the
same thing when beta = 0.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

ALPHAS = [1.0, 0.95, 0.85, 0.7, 0.5]
BETAS = [0.0, 0.25, 0.5, 0.75, 1.0]
FRACTIONS = [0.1, 0.2, 0.3]
N_STEPS = 60          # feed steps shown in the mixing panel


def eigenvalue_table(name, A, deg):
    """Second-largest eigenvalue modulus of P for every beta."""
    rows = []
    for beta in BETAS:
        lambda_2, lambda_min = model.extreme_feed_eigenvalues(A, deg, beta)
        rows.append({
            "network": name, "beta": beta,
            "lambda_2": lambda_2,                  # second largest eigenvalue
            "lambda_min": lambda_min,              # most negative eigenvalue
            "second_eigenvalue_modulus": model.second_eigenvalue_modulus(lambda_2, lambda_min),
        })
    return pd.DataFrame(rows)


def approximation_table(name, A, deg):
    """Approximate and exact apparent share for every alpha, beta and view size p."""
    n = deg.size
    order = measures.connectedness_order(deg)
    rows = []
    for beta in BETAS:
        pi_feed_only = model.stationary_exact(A, deg, beta)      # alpha = 1
        for alpha in ALPHAS:
            pi = model.stationary(A, deg, beta, alpha)           # one solve, reused for every p
            for p in FRACTIONS:
                holders = order[:int(p * n)]
                r = measures.apparent_share(pi_feed_only, holders) / p
                exact = measures.apparent_share(pi, holders)
                approx = measures.approximate_share(p, r, alpha)
                rows.append({"network": name, "beta": beta, "p": p, "alpha": alpha, "r": r,
                             "approx_share": approx, "exact_share": exact,
                             "error": approx - exact})
    return pd.DataFrame(rows)


def share_after_k_steps(A, deg, beta, holders, n_steps):
    """(u P^k)(S) for k = 0..n_steps: share of the view k feed steps after a random jump."""
    P_transpose = model.feed_matrix(A, deg, beta).T.tocsr()
    x = np.ones(deg.size) / deg.size
    shares = [x[holders].sum()]
    for _ in range(n_steps):
        x = P_transpose @ x
        shares.append(x[holders].sum())
    return np.array(shares)


def make_figure(approx, eigen, mixing):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    colors = {"snap": "tab:blue", "simulated": "tab:orange"}

    # Panel 1: approximation against exact, beta = 0, top 20%.
    ax = axes[0]
    for name in networks.NETWORK_NAMES:
        part = approx[(approx["network"] == name) & (approx["beta"] == 0.0) & (approx["p"] == 0.2)]
        label = networks.NETWORK_LABELS[name]
        ax.plot(part["alpha"], part["exact_share"], "o-", color=colors[name], label=f"{label}: exact")
        ax.plot(part["alpha"], part["approx_share"], "x--", color=colors[name], label=f"{label}: approximation")
    ax.set_xlabel("alpha")
    ax.set_ylabel("apparent share of the top-20% view")
    ax.set_title("Approximation vs exact (beta = 0)")
    ax.yaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f}%")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3)

    # Panel 2: why. Share of the view k feed steps after a random jump.
    ax = axes[1]
    for name in networks.NETWORK_NAMES:
        shares = mixing[name]
        ax.plot(range(len(shares)), shares, color=colors[name], label=networks.NETWORK_LABELS[name])
        limit = approx[(approx["network"] == name) & (approx["beta"] == 0.0)
                       & (approx["p"] == 0.2)]["r"].iloc[0] * 0.2
        ax.axhline(limit, color=colors[name], linestyle=":", linewidth=1)
    ax.set_xlabel("k (feed steps since the last random jump)")
    ax.set_ylabel("share of the top-20% view after k steps")
    ax.set_title("Mixing from a random start (dotted = limit p r)")
    ax.yaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f}%")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3)

    # Panel 3: error against the second eigenvalue modulus (one point per network and beta;
    # the CSVs say which beta is which).
    ax = axes[2]
    for name in networks.NETWORK_NAMES:
        errors = approx[(approx["network"] == name) & (approx["alpha"] == 0.85) & (approx["p"] == 0.2)]
        merged = errors.merge(eigen, on=["network", "beta"])
        ax.scatter(merged["second_eigenvalue_modulus"], merged["error"].abs(),
                   color=colors[name], label=networks.NETWORK_LABELS[name])
    ax.set_xlabel("second-largest eigenvalue modulus of P")
    ax.set_ylabel("|approximation - exact|")
    ax.set_yscale("log")
    ax.set_title("Error vs mixing speed (alpha = 0.85, top 20%)")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3)

    fig.savefig(FIGURES / "approximation.png", dpi=200)
    plt.close(fig)


def main():
    approx_parts, eigen_parts, mixing = [], [], {}
    for name in networks.NETWORK_NAMES:
        A, deg = networks.load_network(name)
        eigen_parts.append(eigenvalue_table(name, A, deg))
        approx_parts.append(approximation_table(name, A, deg))
        top20 = measures.connectedness_order(deg)[:int(0.2 * deg.size)]
        mixing[name] = share_after_k_steps(A, deg, 0.0, top20, N_STEPS)

    eigen = pd.concat(eigen_parts)
    approx = pd.concat(approx_parts)
    eigen.to_csv(RESULTS / "eigenvalues.csv", index=False)
    approx.to_csv(RESULTS / "approximation.csv", index=False)
    make_figure(approx, eigen, mixing)

    pd.set_option("display.width", 200)
    print(eigen.round(5).to_string(index=False))
    print()
    print(approx[(approx["p"] == 0.2) & (approx["beta"].isin([0.0, 1.0]))].round(4).to_string(index=False))
    print("\nshare of top-20% view after k feed steps from uniform (k = 0, 1, 2, 5, 10, 60):")
    for name in networks.NETWORK_NAMES:
        print(f"  {name:10s}", np.round(mixing[name][[0, 1, 2, 5, 10, 60]], 4))


if __name__ == "__main__":
    main()
