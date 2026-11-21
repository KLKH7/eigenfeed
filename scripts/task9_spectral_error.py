"""Task 9: an exact eigenvalue formula for the approximation error, and a bound.

Task 6 showed that p [alpha r + (1 - alpha)] is accurate on the simulated network
and far off on SNAP. Here we explain exactly where the error comes from.

Write a_j for the weight that the view puts on eigenvalue lambda_j of P (see
model.spectral_weights). Then

    exact share   = sum_j a_j (1 - alpha) / (1 - alpha lambda_j)
    approximation = a_1 + (1 - alpha) sum_{j >= 2} a_j
    error         = -alpha (1 - alpha) sum_{j >= 2} a_j lambda_j / (1 - alpha lambda_j)

so only eigenvalues close to 1 can contribute much, and
    |error| <= alpha (1 - alpha) * slem / (1 - alpha slem) * sqrt(chi2 * pi1(S) (1 - pi1(S))).

We also test a simple fix: follow the first K feed steps exactly and only then
assume the walk has mixed. K = 1 is the original approximation.
    approx_K = (1 - alpha) sum_{k < K} alpha^k (u P^k)(S) + alpha^K p r
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

ALPHAS = [0.95, 0.85, 0.7, 0.5]
BETA = 0.0
VIEW_FRACTION = 0.2
K_VALUES = [1, 2, 5, 10, 20, 50, 100, 200]
BANDS = [(0.99, 1.0), (0.9, 0.99), (0.5, 0.9), (0.0, 0.5), (-1.0, 0.0)]   # eigenvalue ranges


def error_terms(eigenvalues, weights, alpha):
    """Contribution of each eigenvalue (j >= 2) to approximation - exact."""
    lam, a = eigenvalues[1:], weights[1:]
    return -alpha * (1 - alpha) * a * lam / (1 - alpha * lam)


def k_step_approximation(shares_after_k, limit, alpha, K):
    """Exact for the first K feed steps after a random jump, mixed (share = limit) afterwards."""
    k = np.arange(K)
    return (1 - alpha) * np.sum(alpha ** k * shares_after_k[:K]) + alpha ** K * limit


def analyse(name):
    A, deg = networks.load_network(name)
    n = deg.size
    holders = measures.connectedness_order(deg)[:int(VIEW_FRACTION * n)]
    p = holders.size / n
    pi1 = model.stationary_exact(A, deg, BETA)
    limit = measures.apparent_share(pi1, holders)          # = p r
    eigenvalues, weights = model.spectral_weights(A, deg, BETA, holders)
    slem = max(abs(eigenvalues[1]), abs(eigenvalues[-1]))

    # (u P^k)(S) for k = 0, 1, 2, ... straight from the definition.
    P_transpose = model.feed_matrix(A, deg, BETA).T.tocsr()
    x = np.ones(n) / n
    shares_after_k = []
    for _ in range(max(K_VALUES)):
        shares_after_k.append(x[holders].sum())
        x = P_transpose @ x
    shares_after_k = np.array(shares_after_k)

    formula_rows, band_rows, k_rows = [], [], []
    for alpha in ALPHAS:
        exact = measures.apparent_share(model.stationary(A, deg, BETA, alpha), holders)
        approx = measures.approximate_share(p, limit / p, alpha)
        terms = error_terms(eigenvalues, weights, alpha)
        formula_rows.append({
            "network": name, "alpha": alpha,
            "exact_share_solver": exact,
            "exact_share_spectral": model.share_from_spectrum(eigenvalues, weights, alpha),
            "approx_share": approx,
            "error": approx - exact,
            "error_spectral": terms.sum(),
            "error_bound": model.approximation_error_bound(pi1, limit, slem, alpha),
        })
        for low, high in BANDS:
            in_band = (eigenvalues[1:] > low) & (eigenvalues[1:] <= high)
            band_rows.append({"network": name, "alpha": alpha, "lambda_low": low, "lambda_high": high,
                              "eigenvalues_in_band": int(in_band.sum()),
                              "error_contribution": terms[in_band].sum()})
        for K in K_VALUES:
            approx_K = k_step_approximation(shares_after_k, limit, alpha, K)
            k_rows.append({"network": name, "alpha": alpha, "K": K,
                           "approx_share": approx_K, "error": approx_K - exact})
    return (pd.DataFrame(formula_rows), pd.DataFrame(band_rows), pd.DataFrame(k_rows),
            eigenvalues, weights)


def make_figure(spectra, k_table):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    colors = {"snap": "tab:blue", "simulated": "tab:orange"}

    # Panels 1-2: weight |a_j| that the view puts on each eigenvalue (j >= 2).
    for ax, name in zip(axes[:2], networks.NETWORK_NAMES):
        eigenvalues, weights = spectra[name]
        ax.scatter(eigenvalues[1:], np.abs(weights[1:]), s=6, color=colors[name])
        ax.set_yscale("log")
        ax.set_ylim(1e-9, 1)
        ax.set_xlim(-1, 1.02)
        ax.set_xlabel("eigenvalue lambda_j of P")
        ax.set_ylabel("|a_j|  (weight of the top-20% view)")
        ax.set_title(f"{networks.NETWORK_LABELS[name]}: where the view sits in the spectrum")
        ax.grid(alpha=0.3)

    # Panel 3: error of the K-step approximation, alpha = 0.85.
    ax = axes[2]
    for name in networks.NETWORK_NAMES:
        part = k_table[(k_table["network"] == name) & (k_table["alpha"] == 0.85)]
        ax.loglog(part["K"], part["error"].abs(), "o-", color=colors[name],
                  label=networks.NETWORK_LABELS[name])
    ax.set_xlabel("K (feed steps followed exactly)")
    ax.set_ylabel("|approximation - exact|")
    ax.set_title("K-step approximation (alpha = 0.85)")
    ax.legend(frameon=False)
    ax.grid(alpha=0.3)

    fig.savefig(FIGURES / "spectral_error.png", dpi=200)
    plt.close(fig)


def main():
    formula_parts, band_parts, k_parts, spectra = [], [], [], {}
    for name in networks.NETWORK_NAMES:
        formula, bands, k_table, eigenvalues, weights = analyse(name)
        formula_parts.append(formula)
        band_parts.append(bands)
        k_parts.append(k_table)
        spectra[name] = (eigenvalues, weights)

    formula = pd.concat(formula_parts)
    bands = pd.concat(band_parts)
    k_table = pd.concat(k_parts)
    formula.to_csv(RESULTS / "spectral_error.csv", index=False)
    bands.to_csv(RESULTS / "spectral_error_bands.csv", index=False)
    k_table.to_csv(RESULTS / "k_step_approximation.csv", index=False)
    make_figure(spectra, k_table)

    pd.set_option("display.width", 220)
    print(formula.round(5).to_string(index=False))
    print()
    print(bands[bands["alpha"] == 0.85].round(5).to_string(index=False))
    print()
    print(k_table[k_table["alpha"] == 0.85].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
