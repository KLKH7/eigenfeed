"""Task 3: compute pi on SNAP three ways and report how far apart they are.

(a) sparse linear solve of pi (I - alpha P) = (1 - alpha)/n * 1
(b) power iteration x -> x G from the uniform distribution
(c) one long simulated walk (ergodic time-average)

At alpha = 1 the linear system is singular, so the exact formula pi_i ∝ w_i s_i
takes the place of (a). That makes alpha = 1 a test case with a known answer.
"""

import time

import numpy as np
import pandas as pd

from src import model, networks

RESULTS = networks.REPO_ROOT / "results"

# (alpha, beta) settings to compare.
SETTINGS = [(1.0, 0.0), (0.95, 0.0), (0.85, 0.0), (0.7, 0.0), (0.5, 0.0),
            (1.0, 0.5), (0.85, 0.5), (0.85, 1.0)]
WALK_STEPS = 5_000_000
WALK_SEED = 3
POWER_TOL = 1e-12
# Shorter walks, to see the error shrink like 1/sqrt(number of steps).
WALK_LENGTHS = [10_000, 100_000, 1_000_000, 5_000_000]


def l1(x, y):
    """L1 distance between two distributions (between 0 and 2)."""
    return np.abs(x - y).sum()


def timed(function, *args, **kwargs):
    """Run function and return (result, seconds taken)."""
    start = time.perf_counter()
    result = function(*args, **kwargs)
    return result, time.perf_counter() - start


def compare_one_setting(A, deg, alpha, beta):
    P = model.feed_matrix(A, deg, beta)

    if alpha == 1:
        pi_ref, t_ref = timed(model.stationary_exact, A, deg, beta)
        ref_method = "exact formula"
    else:
        pi_ref, t_ref = timed(model.stationary_solve, P, alpha)
        ref_method = "linear solve"

    (pi_power, iterations), t_power = timed(model.stationary_power, P, alpha, tol=POWER_TOL)
    pi_walk, t_walk = timed(model.stationary_walk, P, alpha, WALK_STEPS, WALK_SEED)

    # Residual ||pi G - pi||_1 of the reference: should be at rounding level.
    residual = l1(model.power_step(pi_ref, P.T.tocsr(), alpha), pi_ref)

    return {
        "alpha": alpha,
        "beta": beta,
        "reference": ref_method,
        "reference_seconds": t_ref,
        "reference_residual_L1": residual,
        "power_iterations": iterations,
        "power_seconds": t_power,
        "walk_steps": WALK_STEPS,
        "walk_seconds": t_walk,
        "L1_reference_vs_power": l1(pi_ref, pi_power),
        "L1_reference_vs_walk": l1(pi_ref, pi_walk),
        "L1_power_vs_walk": l1(pi_power, pi_walk),
    }


def walk_length_table(A, deg, alpha, beta):
    """Error of the simulated walk for several walk lengths."""
    P = model.feed_matrix(A, deg, beta)
    pi_ref = model.stationary_solve(P, alpha)
    rows = []
    for steps in WALK_LENGTHS:
        pi_walk = model.stationary_walk(P, alpha, steps, WALK_SEED)
        rows.append({"alpha": alpha, "beta": beta, "walk_steps": steps,
                     "L1_solve_vs_walk": l1(pi_ref, pi_walk),
                     "sqrt_n_over_steps": np.sqrt(deg.size / steps)})
    return pd.DataFrame(rows)


def main():
    A, deg = networks.load_network("snap")

    rows = []
    for alpha, beta in SETTINGS:
        row = compare_one_setting(A, deg, alpha, beta)
        rows.append(row)
        print(f"alpha={alpha:<4} beta={beta:<4} power: {row['power_iterations']:>6} its, "
              f"L1 to reference {row['L1_reference_vs_power']:.1e} | "
              f"walk: L1 to reference {row['L1_reference_vs_walk']:.4f}")
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "three_ways.csv", index=False)

    lengths = walk_length_table(A, deg, alpha=0.85, beta=0.0)
    lengths.to_csv(RESULTS / "walk_length.csv", index=False)
    print("\nWalk error against walk length (alpha=0.85, beta=0):")
    print(lengths.to_string(index=False))


if __name__ == "__main__":
    main()
