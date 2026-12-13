"""Task 17: how ONE eigenvalue contributes as random exposure changes.

The exact formula (task 9, rewritten in task 16) is

    pi(H) = a_1 + sum_{j >= 2} a_j * sigma_j(eps),
    sigma_j(eps) = eps / ((1 - lambda_j) + eps * lambda_j),

where eps = 1 - alpha is the amount of random exposure, lambda_j is an
eigenvalue of the feed matrix P and a_j is the weight the view puts on it.

sigma_j is the share of the weight a_j that is "felt" at exposure eps. It runs
from 0 (eps = 0) to 1 (eps = 1). Two facts make the picture:

  * if lambda_j = 0 then sigma_j(eps) = eps. This straight line is exactly what
    the textbook shortcut assumes for EVERY eigenvalue;
  * if lambda_j is close to 1 then sigma_j jumps to nearly 1 as soon as eps
    passes about 1 - lambda_j.

This script draws the curves and prints the worked example used in the paper.
There is no randomness here, so there is no seed to fix.

    python -m scripts.task17_one_eigenvalue
"""

import csv
import os

import matplotlib
matplotlib.use("Agg")                      # draw to a file, no window needed
import matplotlib.pyplot as plt
import numpy as np

FIGURE = os.path.join("results", "figures", "one_eigenvalue.png")
TABLE = os.path.join("results", "one_eigenvalue.csv")

EIGENVALUES = [0.99, 0.9, 0.5, 0.0]        # the curves we draw
EXAMPLE_LAMBDA = 0.99                      # the eigenvalue in the worked example
EXAMPLE_WEIGHT = -13.3                     # points; Facebook's weight above 0.99
EXAMPLE_EXPOSURES = [0.01, 0.05, 0.15, 0.5]


def felt_share(eps, lam):
    """sigma(eps) = eps / ((1 - lambda) + eps * lambda): share of a_j felt at eps."""
    return eps / ((1 - lam) + eps * lam)


def half_exposure(lam):
    """The eps at which sigma = 1/2. Solving gives (1 - lambda) / (2 - lambda)."""
    return (1 - lam) / (2 - lam)


def example_rows():
    """Worked example: one eigenvalue, exact contribution against the shortcut's."""
    rows = []
    for eps in EXAMPLE_EXPOSURES:
        exact = EXAMPLE_WEIGHT * felt_share(eps, EXAMPLE_LAMBDA)
        shortcut = EXAMPLE_WEIGHT * eps    # the shortcut puts lambda = 0
        rows.append({"random_exposure": eps,
                     "felt_share": round(felt_share(eps, EXAMPLE_LAMBDA), 4),
                     "exact_points": round(exact, 2),
                     "shortcut_points": round(shortcut, 2)})
    return rows


def save_table(rows):
    with open(TABLE, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def draw(rows):
    eps = np.linspace(0, 0.5, 501)
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.4))

    # Left: the switch-on curve for four eigenvalues.
    for lam in EIGENVALUES:
        style = "--" if lam == 0 else "-"
        label = f"$\\lambda$ = {lam:g}" + (" (the shortcut)" if lam == 0 else "")
        left.plot(eps, felt_share(eps, lam), style, label=label)
    left.axvline(0.05, color="grey", linewidth=0.8, linestyle=":")
    left.set_xlabel("random exposure $\\varepsilon = 1 - \\alpha$")
    left.set_ylabel("share of the weight felt, $\\sigma(\\varepsilon)$")
    left.set_title("One curve per eigenvalue")
    left.legend(frameon=False, fontsize=8)

    # Right: the worked example, in percentage points of apparent share.
    right.plot(eps, EXAMPLE_WEIGHT * felt_share(eps, EXAMPLE_LAMBDA),
               label=f"exact term, $\\lambda$ = {EXAMPLE_LAMBDA:g}")
    right.plot(eps, EXAMPLE_WEIGHT * eps, "--", label="what the shortcut assumes")
    right.axvline(0.05, color="grey", linewidth=0.8, linestyle=":")
    right.set_xlabel("random exposure $\\varepsilon = 1 - \\alpha$")
    right.set_ylabel("change in apparent share (points)")
    right.set_title(f"One term with weight {EXAMPLE_WEIGHT:g} points")
    right.legend(frameon=False, fontsize=8)

    fig.tight_layout()
    fig.savefig(FIGURE, dpi=200)


def main():
    rows = example_rows()
    save_table(rows)
    draw(rows)
    for lam in EIGENVALUES:
        print(f"lambda = {lam:<5g} half of the weight is felt at eps = {half_exposure(lam):.4f}")
    for row in rows:
        print(row)


if __name__ == "__main__":
    main()
