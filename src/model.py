"""The feed model: a random walk on a friendship network.

Notation (same as the report):
    A       symmetric adjacency matrix, deg[i] = d_i
    w_j     = d_j ** beta          popularity weight (beta >= 0 is the boost)
    s_i     = sum_k A_ik w_k       total weight of i's friends
    P_ij    = A_ij w_j / s_i       feed: move from i to friend j
    G       = alpha P + (1 - alpha)/n J    with random exposure
    pi      stationary distribution, pi G = pi

All vectors are row vectors, so one step of the walk is  x -> x G.
"""

import bisect

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# ---------------------------------------------------------------- building P and G

def popularity_weights(deg, beta):
    """w_j = d_j ** beta."""
    return deg ** beta


def friend_weight_sums(A, w):
    """s_i = sum_k A_ik w_k."""
    return A @ w


def feed_matrix(A, deg, beta):
    """Sparse transition matrix P with P_ij = A_ij w_j / s_i. Each row sums to 1."""
    w = popularity_weights(deg, beta)
    W = A @ sp.diags(w)                      # W_ij = A_ij w_j
    s = np.asarray(W.sum(axis=1)).ravel()    # row sums of W are the s_i
    return (sp.diags(1 / s) @ W).tocsr()


def exposure_matrix(P, alpha):
    """Dense G = alpha P + (1 - alpha)/n J. Only for small examples (it is n x n)."""
    n = P.shape[0]
    return alpha * P.toarray() + (1 - alpha) / n


# ---------------------------------------------------------------- pi, four ways

def stationary_exact(A, deg, beta):
    """Exact formula when alpha = 1:  pi_i is proportional to w_i s_i.

    Why: w_i s_i P_ij = w_i A_ij w_j is symmetric in i and j (detailed balance),
    so summing over i gives (pi P)_j = pi_j.
    """
    w = popularity_weights(deg, beta)
    s = friend_weight_sums(A, w)
    pi = w * s
    return pi / pi.sum()


def stationary_solve(P, alpha):
    """Sparse linear solve of  pi (I - alpha P) = (1 - alpha)/n * 1.

    This is pi G = pi rewritten using pi J = 1 (because pi sums to 1).
    It needs alpha < 1: at alpha = 1 the matrix I - P is singular.
    """
    if alpha >= 1:
        raise ValueError("alpha must be < 1 for the linear solve; use stationary_exact")
    n = P.shape[0]
    # pi is a row vector, so we solve the transposed system (I - alpha P)^T pi^T = b.
    M = (sp.identity(n) - alpha * P).T.tocsc()
    b = (1 - alpha) / n * np.ones(n)
    pi = spla.spsolve(M, b)
    return pi / pi.sum()


def stationary(A, deg, beta, alpha):
    """Reference pi: exact formula at alpha = 1, linear solve otherwise."""
    if alpha == 1:
        return stationary_exact(A, deg, beta)
    return stationary_solve(feed_matrix(A, deg, beta), alpha)


def power_step(x, P_transpose, alpha):
    """One step x -> x G, without ever building the dense matrix G.

    x G = alpha x P + (1 - alpha)/n * (sum of x) * 1, and x sums to 1.
    """
    n = x.size
    return alpha * (P_transpose @ x) + (1 - alpha) / n


def stationary_power(P, alpha, tol=1e-12, max_iter=200_000):
    """Power iteration from the uniform distribution.

    Stops when one more step changes x by less than tol in L1.
    Returns (pi, number of iterations used).
    """
    n = P.shape[0]
    P_transpose = P.T.tocsr()
    x = np.ones(n) / n
    for k in range(1, max_iter + 1):
        x_new = power_step(x, P_transpose, alpha)
        change = np.abs(x_new - x).sum()
        x = x_new
        if change < tol:
            break
    return x / x.sum(), k


def power_iteration_errors(P, alpha, pi, n_steps):
    """L1 error ||x_k - pi||_1 for k = 0..n_steps, starting from uniform."""
    n = P.shape[0]
    P_transpose = P.T.tocsr()
    x = np.ones(n) / n
    errors = [np.abs(x - pi).sum()]
    for _ in range(n_steps):
        x = power_step(x, P_transpose, alpha)
        errors.append(np.abs(x - pi).sum())
    return np.array(errors)


def stationary_walk(P, alpha, n_steps, seed, start=0):
    """Simulate one long walk and return the fraction of time spent at each account.

    By the ergodic theorem this time-average converges to pi as n_steps grows.
    Each step: with probability alpha follow the feed (row of P),
    otherwise jump to a uniformly random account.
    """
    n = P.shape[0]
    P = P.tocsr()
    # For each account: its friends, and the running total of the feed probabilities.
    friends = []
    cumulative = []
    for i in range(n):
        lo, hi = P.indptr[i], P.indptr[i + 1]
        friends.append(P.indices[lo:hi].tolist())
        cumulative.append(np.cumsum(P.data[lo:hi]).tolist())

    # Draw all the random numbers up front (fast, and fixed by the seed).
    rng = np.random.default_rng(seed)
    follow_feed = (rng.random(n_steps) < alpha).tolist()
    u = rng.random(n_steps).tolist()
    random_account = rng.integers(n, size=n_steps).tolist()

    visits = np.zeros(n)
    current = start
    for t in range(n_steps):
        if follow_feed[t]:
            # Pick friend k with probability P[current, k]: first k whose running total exceeds u.
            k = bisect.bisect_right(cumulative[current], u[t])
            k = min(k, len(friends[current]) - 1)   # guard against rounding in the last total
            current = friends[current][k]
        else:
            current = random_account[t]
        visits[current] += 1
    return visits / n_steps


# ---------------------------------------------------------------- eigenvalues of P

def symmetric_form(A, deg, beta):
    """Symmetric matrix S with the same eigenvalues as P.

    P is not symmetric, but S = C P C^{-1} with C = diag(sqrt(w_i s_i)) is:
        S_ij = A_ij sqrt(w_i w_j) / sqrt(s_i s_j).
    Similar matrices have the same eigenvalues, so the eigenvalues of P are real,
    and we can use the accurate solvers for symmetric matrices.
    """
    w = popularity_weights(deg, beta)
    s = friend_weight_sums(A, w)
    scale = sp.diags(np.sqrt(w / s))
    return scale @ A @ scale


def feed_eigenvalues(A, deg, beta):
    """All eigenvalues of P, largest first. Dense, so best for small examples (slow at n = 4039)."""
    S = symmetric_form(A, deg, beta).toarray()
    return np.sort(np.linalg.eigvalsh(S))[::-1]


def extreme_feed_eigenvalues(A, deg, beta):
    """(lambda_2, lambda_min): second-largest and most negative eigenvalue of P.

    Uses the sparse symmetric solver, which only finds the few eigenvalues at each
    end of the spectrum. That is all we need: the largest is 1, and the
    second-largest modulus is the bigger of |lambda_2| and |lambda_min|.
    """
    S = symmetric_form(A, deg, beta)
    largest = spla.eigsh(S, k=3, which="LA", return_eigenvectors=False)
    smallest = spla.eigsh(S, k=1, which="SA", return_eigenvectors=False)
    lambda_2 = np.sort(largest)[::-1][1]
    return lambda_2, smallest[0]


def second_eigenvalue_modulus(lambda_2, lambda_min):
    """Second-largest |eigenvalue| of P. It sets how fast x P^k settles (like |lambda_2|^k)."""
    return max(abs(lambda_2), abs(lambda_min))
