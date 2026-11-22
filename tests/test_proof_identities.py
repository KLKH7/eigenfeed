"""Numerical check of every numbered equation in reports/spectral-formula/spectral_formula_proof.tex.

Run on a small network with friend circles, for a neutral and a biased feed, so
that the shortcut is noticeably wrong and nothing passes by accident.
"""

import networkx as nx
import numpy as np
import pytest

from src import measures, model, networks

ALPHA = 0.85
N_HOLDERS = 60


@pytest.fixture(scope="module", params=[0.0, 0.7])
def setup(request):
    beta = request.param
    graph = nx.connected_watts_strogatz_graph(300, 6, 0.05, seed=1)
    A, deg = networks.adjacency_and_degrees(graph)
    n = deg.size
    holders = measures.connectedness_order(deg)[:N_HOLDERS]
    one_H = np.zeros(n)
    one_H[holders] = 1
    P = model.feed_matrix(A, deg, beta).toarray()
    pi1 = model.stationary_exact(A, deg, beta)
    c = np.sqrt(pi1)
    S = (c[:, None] * P) / c[None, :]                 # S = C P C^{-1}
    lam, V = np.linalg.eigh(S)
    lam, V = lam[::-1], V[:, ::-1]                    # largest eigenvalue first
    x = (np.ones(n) / n / c) @ V                      # x_j = u C^{-1} v_j
    y = V.T @ (c * one_H)                             # y_j = v_j^T C 1_H
    pi = model.stationary(A, deg, beta, ALPHA)
    return dict(n=n, P=P, pi1=pi1, S=S, lam=lam, V=V, x=x, y=y, a=x * y, pi=pi,
                one_H=one_H, p=N_HOLDERS / n, u=np.ones(n) / n)


def test_lemma_1_pi1_is_stationary_for_P(setup):
    assert np.allclose(setup["pi1"] @ setup["P"], setup["pi1"])


def test_lemma_2_S_is_symmetric_and_eq_1(setup):
    S, lam, V, pi1, P = (setup[k] for k in ["S", "lam", "V", "pi1", "P"])
    assert np.allclose(S, S.T)
    assert np.isclose(lam[0], 1) and lam[1] < 1 and lam[-1] >= -1
    assert np.allclose(np.abs(V[:, 0]), np.sqrt(pi1))          # v_1 = C 1 (up to sign)
    c = np.sqrt(pi1)
    P_cubed = ((V * lam ** 3) @ V.T) * c[None, :] / c[:, None]  # C^{-1} S^3 C
    assert np.allclose(P_cubed, np.linalg.matrix_power(P, 3))


def test_lemma_3_eq_2_series_for_pi(setup):
    u, P, pi = setup["u"], setup["P"], setup["pi"]
    total, term = np.zeros_like(u), u.copy()
    for k in range(400):
        total += (1 - ALPHA) * ALPHA ** k * term
        term = term @ P
    assert np.allclose(total, pi)


@pytest.mark.parametrize("k", [0, 1, 2, 7])
def test_eq_4_share_after_k_steps(setup, k):
    direct = setup["u"] @ np.linalg.matrix_power(setup["P"], k) @ setup["one_H"]
    assert np.isclose(direct, np.sum(setup["a"] * setup["lam"] ** k))


def test_eq_5_first_weight_and_sum_of_weights(setup):
    assert np.isclose(setup["a"][0], setup["pi1"] @ setup["one_H"])
    assert np.isclose(setup["a"].sum(), setup["p"])


def test_eq_6_exact_share(setup):
    a, lam = setup["a"], setup["lam"]
    assert np.isclose(setup["pi"] @ setup["one_H"], np.sum(a * (1 - ALPHA) / (1 - ALPHA * lam)))


def shortcut(setup):
    r = (setup["pi1"] @ setup["one_H"]) / setup["p"]
    return setup["p"] * (ALPHA * r + (1 - ALPHA))


def test_eq_7_error_of_the_shortcut(setup):
    a, lam = setup["a"][1:], setup["lam"][1:]
    error = shortcut(setup) - setup["pi"] @ setup["one_H"]
    assert abs(error) > 1e-3                           # the check is not vacuous
    assert np.isclose(error, -ALPHA * (1 - ALPHA) * np.sum(a * lam / (1 - ALPHA * lam)))


def test_eq_8_bound_and_eqs_9_10_parseval(setup):
    x, y, lam, pi1, n = (setup[k] for k in ["x", "y", "lam", "pi1", "n"])
    share1 = pi1 @ setup["one_H"]
    chi2 = np.sum(1 / pi1) / n ** 2 - 1
    assert np.isclose(abs(x[0]), 1) and np.isclose(np.sum(x[1:] ** 2), chi2)                 # eq. 9
    assert np.isclose(abs(y[0]), share1) and np.isclose(np.sum(y[1:] ** 2), share1 * (1 - share1))  # eq. 10
    assert np.isclose(chi2, np.sum((1 / n - pi1) ** 2 / pi1))                                # remark
    rho = max(abs(lam[1]), abs(lam[-1]))
    error = shortcut(setup) - setup["pi"] @ setup["one_H"]
    bound = ALPHA * (1 - ALPHA) * rho / (1 - ALPHA * rho) * np.sqrt(chi2 * share1 * (1 - share1))
    assert abs(error) <= bound
    assert np.isclose(bound, model.approximation_error_bound(pi1, share1, rho, ALPHA))


@pytest.mark.parametrize("K", [1, 2, 5, 20])
def test_eq_11_error_of_the_K_step_repair(setup, K):
    a, lam, u, P = setup["a"], setup["lam"], setup["u"], setup["P"]
    T_K, term = 0.0, u.copy()
    for k in range(K):
        T_K += (1 - ALPHA) * ALPHA ** k * (term @ setup["one_H"])
        term = term @ P
    T_K += ALPHA ** K * a[0]
    if K == 1:
        assert np.isclose(T_K, shortcut(setup))
    predicted = -(1 - ALPHA) * np.sum(a[1:] * (ALPHA * lam[1:]) ** K / (1 - ALPHA * lam[1:]))
    assert np.isclose(T_K - setup["pi"] @ setup["one_H"], predicted)


@pytest.mark.parametrize("m", [0, 5, 50, 299])
def test_eq_12_error_of_the_corrected_shortcut(setup, m):
    a, lam, p = setup["a"], setup["lam"], setup["p"]
    Q = model.corrected_share(p, lam[:m + 1], a[:m + 1], ALPHA)
    rest_a, rest_lam = a[m + 1:], lam[m + 1:]
    predicted = -ALPHA * (1 - ALPHA) * np.sum(rest_a * rest_lam / (1 - ALPHA * rest_lam))
    assert np.isclose(Q - setup["pi"] @ setup["one_H"], predicted)
