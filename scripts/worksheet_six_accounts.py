"""Worksheet: check the proof by hand on the six-account example.

Friendships A-B, A-C, A-D, B-E, B-F, neutral feed (beta = 0), view held by H = {A, B}.
Work each step out on paper first, then run

    python -m scripts.worksheet_six_accounts

and compare. The step numbers match reports/spectral-formula/spectral_formula_proof.pdf.
"""

import numpy as np

from src import model, networks

NAMES = list("ABCDEF")
HOLDERS = [0, 1]            # A and B
ALPHA = 0.85
BETA = 0.0

np.set_printoptions(precision=4, suppress=True, linewidth=120)


def show(title, value):
    print(f"\n--- {title} ---")
    print(value)


def view_weights(pi1, vectors, holders):
    """Weights a_j of the view on each eigenvalue: equation (3) of the proof.

        a_j = (u C^{-1} v_j) * (v_j^T C 1_H)

    pi1      stationary distribution of P, length n
    vectors  n x n array whose column j is the unit eigenvector v_j of S
    holders  list of the accounts that hold the view
    Returns an array of length n, one weight per column of `vectors`.
    """
    n = pi1.size
    c = np.sqrt(pi1)                        # diagonal of C
    u = np.ones(n) / n                      # reader starting at a random account
    one_H = np.zeros(n)
    one_H[holders] = 1                      # 1 for accounts holding the view

    # Each weight is a product of two dot products with eigenvector v_j:
    reader_part = (u / c) @ vectors         # u C^{-1} v_j, for every j at once
    view_part = (c * one_H) @ vectors       # v_j^T C 1_H, for every j at once
    return reader_part * view_part


def main():
    A, deg = networks.six_account_example()
    n = deg.size
    p = len(HOLDERS) / n
    one_H = np.zeros(n)
    one_H[HOLDERS] = 1
    u = np.ones(n) / n

    # Setting: the feed matrix.
    P = model.feed_matrix(A, deg, BETA).toarray()
    show("degrees d (A..F)", deg)
    show("feed matrix P (row i = where a reader at account i goes next)", P)

    # Lemma 1: pi1_i = d_i / sum of degrees is stationary for P.
    pi1 = model.stationary_exact(A, deg, BETA)
    show("Lemma 1: pi1 = d / 10", pi1)
    show("Lemma 1: pi1 P (should equal pi1)", pi1 @ P)

    # Lemma 2: S = C P C^{-1} is symmetric although P is not.
    c = np.sqrt(pi1)
    S = (c[:, None] * P) / c[None, :]
    show("Lemma 2: S = C P C^{-1}", S)
    print("P symmetric?", np.allclose(P, P.T), "   S symmetric?", np.allclose(S, S.T))
    eigenvalues, vectors = np.linalg.eigh(S)
    eigenvalues, vectors = eigenvalues[::-1], vectors[:, ::-1]        # largest first
    show("Lemma 2: eigenvalues of S (and of P), largest first", eigenvalues)
    show("Lemma 2: first eigenvector v_1 (should be +-sqrt(pi1))", vectors[:, 0])
    print("sqrt(pi1) =", c)

    # Lemma 3: pi = (1 - alpha) sum_k alpha^k u P^k.
    pi = model.stationary(A, deg, BETA, ALPHA)
    series, term = np.zeros(n), u.copy()
    for k in range(300):
        series += (1 - ALPHA) * ALPHA ** k * term
        term = term @ P
    show(f"Lemma 3: pi at alpha = {ALPHA} from the linear solve", pi)
    show("Lemma 3: pi from the first 300 terms of the series", series)

    # Theorem 1: the weights of the view and everything that follows from them.
    try:
        a = view_weights(pi1, vectors, HOLDERS)
    except NotImplementedError:
        print("\nTheorem 1 onwards: fill in view_weights (TODO(human)) to continue.")
        return

    show("Theorem 1: weights a_j", a)
    print(f"a_1 = {a[0]:.4f}   (should be pi1(H) = {pi1 @ one_H:.4f})")
    print(f"sum of a_j = {a.sum():.4f}   (should be p = {p:.4f})")

    print("\nequation (4): share k steps after a random jump")
    for k in range(5):
        direct = u @ np.linalg.matrix_power(P, k) @ one_H
        from_weights = np.sum(a * eigenvalues ** k)
        print(f"  k = {k}:  u P^k 1_H = {direct:.4f}    sum a_j lambda_j^k = {from_weights:.4f}")

    exact = pi @ one_H
    formula = np.sum(a * (1 - ALPHA) / (1 - ALPHA * eigenvalues))
    r = (pi1 @ one_H) / p
    shortcut = p * (ALPHA * r + (1 - ALPHA))
    error_formula = -ALPHA * (1 - ALPHA) * np.sum(a[1:] * eigenvalues[1:] / (1 - ALPHA * eigenvalues[1:]))
    print(f"\nequation (6): exact share pi(H) = {exact:.4f}    formula = {formula:.4f}")
    print(f"shortcut p[alpha r + (1 - alpha)] = {shortcut:.4f}   with r = {r:.4f}")
    print(f"equation (7): shortcut - exact = {shortcut - exact:.4f}    formula = {error_formula:.4f}")

    checks = [np.isclose(a[0], pi1 @ one_H), np.isclose(a.sum(), p),
              np.isclose(formula, exact), np.isclose(error_formula, shortcut - exact)]
    print("\nall four checks pass:", all(checks))


if __name__ == "__main__":
    main()
