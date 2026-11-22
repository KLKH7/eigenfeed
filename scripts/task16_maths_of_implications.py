"""Task 16: the mathematics behind three statements we make about the results.

1. "Distortion is covariance."  For any view H,
       apparent share - true share = pi(H) - p = n * Cov(pi_i, h_i),
   where h_i = 1 if account i holds the view. So a view is over-represented
   exactly as far as holding it goes together with being visible.

2. "A small dose of random exposure does most of the work."  Write
   eps = 1 - alpha for the amount of random exposure. The exact formula of
   task 9 can be rewritten as
       pi(H) = a_1 + sum_{j >= 2} a_j * eps / ((1 - lambda_j) + eps * lambda_j).
   The factor after a_j runs from 0 (eps = 0) to 1 (eps = 1) and reaches 1/2 at
       eps_half = (1 - lambda_j) / (2 - lambda_j).
   So the part of the view that sits on eigenvalue lambda_j is "switched on"
   once random exposure passes roughly 1 - lambda_j. Eigenvalues near 1 switch
   on almost at once. We tabulate, for each range of eigenvalues, how much
   weight the top-20% view has there and how much of it is switched on at 5%
   random exposure.

3. "Communities cause eigenvalues near 1."  For a set S of accounts let
       Phi(S) = (probability flow out of S per step) / pi1(S)
   be its bottleneck ratio. A standard result (Cheeger's inequality, e.g.
   Levin and Peres, Markov Chains and Mixing Times, Theorem 13.10) says
       Phi_min^2 / 2  <=  1 - lambda_2  <=  2 * Phi_min
   where Phi_min is the smallest Phi(S) over sets with pi1(S) <= 1/2. So one
   community that is hard to leave forces lambda_2 close to 1. We compute
   Phi(S) for each Louvain community and compare 2 * Phi with 1 - lambda_2.
   For beta = 0, Phi(S) is just (friendships leaving S) / (sum of degrees in S),
   which rewiring inside communities cannot change.
"""

import numpy as np
import pandas as pd

from scripts import task12_which_structure
from src import measures, model, networks

RESULTS = networks.REPO_ROOT / "results"

NAMES = ["snap", "lastfm", "simulated"]
BETA = 0.0
VIEW_FRACTION = 0.2
EXPOSURES = [0.01, 0.05, 0.15, 0.5]                     # eps = 1 - alpha
BANDS = [(0.99, 1.0), (0.9, 0.99), (0.5, 0.9), (0.0, 0.5), (-1.0, 0.0)]


def distortion_as_covariance(pi, holders):
    """n * Cov(pi_i, h_i), with the covariance taken over the n accounts."""
    n = pi.size
    h = np.zeros(n)
    h[holders] = 1
    return n * (np.mean(pi * h) - np.mean(pi) * np.mean(h))


def switched_on(eigenvalues, eps):
    """Factor eps / ((1 - lambda) + eps lambda): how much of each eigenvalue's weight is felt."""
    return eps / ((1 - eigenvalues) + eps * eigenvalues)


def half_exposure(eigenvalue):
    """Random exposure at which an eigenvalue's weight is half switched on."""
    return (1 - eigenvalue) / (2 - eigenvalue)


def bottleneck_ratio(A, deg, beta, members):
    """Phi(S) = sum_{i in S, j not in S} pi1_i P_ij / pi1(S)."""
    w = model.popularity_weights(deg, beta)
    inside = np.zeros(deg.size)
    inside[members] = 1
    # pi1_i P_ij = A_ij w_i w_j / Z, so the flow out of S is (w on S) A (w off S) / Z.
    flow_out = (w * inside) @ (A @ (w * (1 - inside)))
    stationary_mass = (w * inside) @ (A @ w)            # = Z * pi1(S)
    return flow_out / stationary_mass


def analyse(name):
    A, deg = networks.load_network(name)
    n = deg.size
    holders = measures.connectedness_order(deg)[:int(VIEW_FRACTION * n)]
    p = holders.size / n
    eigenvalues, weights = model.spectral_weights(A, deg, BETA, holders)
    lam, a = eigenvalues[1:], weights[1:]               # j >= 2

    # 1. distortion as covariance, and 2. the switch-on form of the exact formula.
    check_rows = []
    for eps in EXPOSURES:
        pi = model.stationary(A, deg, BETA, 1 - eps)
        exact = measures.apparent_share(pi, holders)
        check_rows.append({
            "network": name, "random_exposure": eps, "true_share": p, "exact_share": exact,
            "distortion": exact - p,
            "n_times_covariance": distortion_as_covariance(pi, holders),
            "switch_on_formula": weights[0] + np.sum(a * switched_on(lam, eps)),
        })

    band_rows = []
    for low, high in BANDS:
        in_band = (lam > low) & (lam <= high)
        row = {"network": name, "lambda_low": low, "lambda_high": high,
               "eigenvalues_in_band": int(in_band.sum()),
               "weight": a[in_band].sum(),
               "half_exposure_at_top_of_band": half_exposure(min(high, lam.max()))}
        for eps in EXPOSURES:
            row[f"felt_at_{eps}"] = np.sum(a[in_band] * switched_on(lam[in_band], eps))
        band_rows.append(row)

    # The first-order effect of random exposure: d pi(H) / d eps at eps = 0.
    slope_rows = [{
        "network": name,
        "share_at_alpha_1": weights[0],
        "slope_exact": np.sum(a / (1 - lam)),            # sum_j a_j / (1 - lambda_j)
        "slope_shortcut": np.sum(a),                     # = p - p r
        "second_eigenvalue": lam[0],
    }]

    # 3. bottleneck ratios of the communities (only the two real networks have them).
    bottleneck_rows = []
    if name in task12_which_structure.GRAPHS:
        graph = task12_which_structure.GRAPHS[name]()
        communities, _ = task12_which_structure.find_communities(graph)
        nodes = sorted(graph.nodes())
        position = {account: k for k, account in enumerate(nodes)}
        pi1 = model.stationary_exact(A, deg, BETA)
        gap = 1 - lam[0]
        for number, community in enumerate(communities):
            members = np.array([position[account] for account in community])
            mass = pi1[members].sum()
            if mass > 0.5:
                continue                                 # Cheeger's inequality uses sets with at most half the mass
            phi = bottleneck_ratio(A, deg, BETA, members)
            bottleneck_rows.append({
                "network": name, "community": number, "accounts": members.size,
                "pi1_mass": mass, "bottleneck_ratio": phi,
                "upper_bound_on_gap": 2 * phi, "spectral_gap": gap,
            })
    return (pd.DataFrame(check_rows), pd.DataFrame(band_rows), pd.DataFrame(slope_rows),
            pd.DataFrame(bottleneck_rows))


def main():
    pd.set_option("display.width", 250)
    parts = [analyse(name) for name in NAMES]
    checks, bands, slopes, bottlenecks = (pd.concat(tables) for tables in zip(*parts))
    checks.to_csv(RESULTS / "implications_identities.csv", index=False)
    bands.to_csv(RESULTS / "implications_switch_on.csv", index=False)
    slopes.to_csv(RESULTS / "implications_slopes.csv", index=False)
    bottlenecks.to_csv(RESULTS / "implications_bottlenecks.csv", index=False)

    print(checks.round(6).to_string(index=False), "\n")
    print(bands.round(4).to_string(index=False), "\n")
    print(slopes.round(4).to_string(index=False), "\n")
    print(bottlenecks.sort_values(["network", "bottleneck_ratio"]).round(5).to_string(index=False), "\n")
    summary = bottlenecks.groupby("network", sort=False).agg(
        communities=("bottleneck_ratio", "size"), smallest_ratio=("bottleneck_ratio", "min"),
        spectral_gap=("spectral_gap", "first"))
    # Any set gives an upper bound on the gap; the best community gives the tightest of ours.
    summary["upper_bound_on_gap"] = 2 * summary["smallest_ratio"]
    pd.set_option("display.max_columns", None)
    print(summary.round(6))


if __name__ == "__main__":
    main()
