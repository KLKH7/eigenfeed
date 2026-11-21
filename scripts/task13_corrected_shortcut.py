"""Task 13: a corrected shortcut. How many eigenvalues does it take?

The shortcut p[alpha r + (1 - alpha)] treats every eigenvalue of P except
lambda_1 = 1 as if it were 0. Task 9 showed its error is a sum with one term per
eigenvalue. So we can repair it step by step: treat the m largest eigenvalues
after lambda_1 exactly and only the rest as 0 (model.corrected_share).

    m = 0          the original shortcut
    m = n - 1      the exact apparent share

Question: how large must m be before the corrected shortcut is within 1 point,
or 0.1 points, of the exact share?

We try two orders for adding eigenvalues:
    largest   the m largest eigenvalues. These are the ones a sparse solver can
              find without computing the whole spectrum.
    best      the m eigenvalues with the largest error terms. This needs the
              whole spectrum, so it is not a practical method; it shows the
              fewest terms any choice could get away with.

For comparison we also run the other repair from task 9 on all three networks:
follow the first K feed steps exactly, then assume the walk has mixed. That one
needs no eigenvalues at all, only K multiplications by P.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from scripts import task9_spectral_error
from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"
FIGURES = RESULTS / "figures"

NAMES = ["snap", "lastfm", "simulated"]
ALPHAS = [0.95, 0.85, 0.7, 0.5]
BETA = 0.0
VIEW_FRACTION = 0.2
M_VALUES = [0, 1, 2, 3, 6, 10, 20, 50, 100, 200, 500, 1000, 2000]
TOLERANCES = [0.01, 0.001]      # 1 point and 0.1 points
K_VALUES = [1, 2, 5, 10, 20, 50, 100]
SPARSE_M = 20                   # check that the sparse solver gives the same correction


def error_terms(eigenvalues, weights, alpha):
    """Contribution of each eigenvalue (j >= 2) to shortcut - exact (as in task 9)."""
    lam, a = eigenvalues[1:], weights[1:]
    return -alpha * (1 - alpha) * a * lam / (1 - alpha * lam)


def errors_after_m_terms(terms, order):
    """Error left after correcting the first m eigenvalues in `order`, for m = 0, 1, 2, ..."""
    total = terms.sum()
    return total - np.concatenate([[0.0], np.cumsum(terms[order])])


def terms_needed(errors, tolerance):
    """Smallest m after which the error stays below the tolerance for every larger m."""
    too_big = np.nonzero(np.abs(errors) >= tolerance)[0]
    return 0 if too_big.size == 0 else int(too_big[-1] + 1)


def analyse(name):
    A, deg = networks.load_network(name)
    n = deg.size
    holders = measures.connectedness_order(deg)[:int(VIEW_FRACTION * n)]
    p = holders.size / n
    eigenvalues, weights = model.spectral_weights(A, deg, BETA, holders)
    sparse_values, sparse_weights = model.leading_spectral_weights(A, deg, BETA, holders, SPARSE_M)

    # (u P^k)(S) for k = 0, 1, 2, ... for the K-step repair.
    P_transpose = model.feed_matrix(A, deg, BETA).T.tocsr()
    x = np.ones(n) / n
    shares_after_k = []
    for _ in range(max(K_VALUES)):
        shares_after_k.append(x[holders].sum())
        x = P_transpose @ x
    shares_after_k = np.array(shares_after_k)
    limit = weights[0]                                   # a_1 = p r

    curve_rows, needed_rows, check_rows, k_rows = [], [], [], []
    for alpha in ALPHAS:
        exact = model.share_from_spectrum(eigenvalues, weights, alpha)
        terms = error_terms(eigenvalues, weights, alpha)
        orders = {
            "largest": np.arange(terms.size),            # eigenvalues are already sorted
            "best": np.argsort(-np.abs(terms)),
        }
        for order_name, order in orders.items():
            errors = errors_after_m_terms(terms, order)
            for m in M_VALUES:
                curve_rows.append({"network": name, "alpha": alpha, "order": order_name, "m": m,
                                   "corrected_share": exact + errors[m], "exact_share": exact,
                                   "error": errors[m]})
            row = {"network": name, "alpha": alpha, "order": order_name,
                   "shortcut_error": errors[0]}
            for tolerance in TOLERANCES:
                row[f"terms_for_{100 * tolerance:g}_points"] = terms_needed(errors, tolerance)
            needed_rows.append(row)

        for K in K_VALUES:
            approx_K = task9_spectral_error.k_step_approximation(shares_after_k, limit, alpha, K)
            k_rows.append({"network": name, "alpha": alpha, "K": K,
                           "approx_share": approx_K, "error": approx_K - exact})

        # The practical version: m largest eigenvalues from the sparse solver only.
        dense = model.corrected_share(p, eigenvalues[:SPARSE_M + 1], weights[:SPARSE_M + 1], alpha)
        sparse = model.corrected_share(p, sparse_values, sparse_weights, alpha)
        check_rows.append({"network": name, "alpha": alpha, "m": SPARSE_M, "exact_share": exact,
                           "corrected_dense": dense, "corrected_sparse": sparse,
                           "sparse_minus_dense": sparse - dense, "error": sparse - exact})
    return (pd.DataFrame(curve_rows), pd.DataFrame(needed_rows), pd.DataFrame(check_rows),
            pd.DataFrame(k_rows))


def make_figure(curves):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    colors = {"snap": "tab:blue", "lastfm": "tab:red", "simulated": "tab:orange"}
    for ax, order_name, title in zip(
            axes, ["largest", "best"],
            ["Correct the m largest eigenvalues", "Correct the m most important eigenvalues"]):
        for name in NAMES:
            part = curves[(curves["network"] == name) & (curves["alpha"] == 0.85)
                          & (curves["order"] == order_name)]
            # m = 0 cannot go on a log axis, so the shortcut is drawn at m = 0.5.
            ax.loglog(part["m"].replace(0, 0.5), 100 * part["error"].abs(), "o-",
                      color=colors[name], label=networks.NETWORK_LABELS[name])
        ax.axhline(1, color="gray", linestyle=":", linewidth=1)
        ax.axhline(0.1, color="gray", linestyle=":", linewidth=1)
        ax.set_ylim(1e-4, 30)
        ax.set_xlabel("m = eigenvalues treated exactly (leftmost point = plain shortcut)")
        ax.set_ylabel("|corrected shortcut - exact|  (percentage points)")
        ax.set_title(title)
        ax.legend(frameon=False)
        ax.grid(alpha=0.3)
    fig.suptitle("Corrected shortcut, top-20% view, alpha = 0.85 (dotted: 1 point and 0.1 points)")
    fig.savefig(FIGURES / "corrected_shortcut.png", dpi=200)
    plt.close(fig)


def main():
    pd.set_option("display.width", 250)
    curve_parts, needed_parts, check_parts, k_parts = [], [], [], []
    for name in NAMES:
        curves, needed, check, k_table = analyse(name)
        k_parts.append(k_table)
        curve_parts.append(curves)
        needed_parts.append(needed)
        check_parts.append(check)
        print(f"done: {name}", flush=True)
    curves = pd.concat(curve_parts)
    needed = pd.concat(needed_parts)
    check = pd.concat(check_parts)
    k_table = pd.concat(k_parts)
    k_table.to_csv(RESULTS / "corrected_shortcut_k_step.csv", index=False)
    curves.to_csv(RESULTS / "corrected_shortcut.csv", index=False)
    needed.to_csv(RESULTS / "corrected_shortcut_terms_needed.csv", index=False)
    check.to_csv(RESULTS / "corrected_shortcut_sparse_check.csv", index=False)
    make_figure(curves)

    print(needed.round(5).to_string(index=False), "\n")
    wide = curves[(curves["alpha"] == 0.85) & (curves["order"] == "largest")]
    print((100 * wide.pivot(index="m", columns="network", values="error")[NAMES]).round(3), "\n")
    print(check.to_string(index=False), "\n")
    k_wide = k_table[k_table["alpha"] == 0.85]
    print((100 * k_wide.pivot(index="K", columns="network", values="error")[NAMES]).round(3))


if __name__ == "__main__":
    main()
