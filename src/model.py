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
    # The solver is iterative. Without v0 it starts from a random vector, and the
    # answer changes in the last decimals from run to run; a fixed start avoids that.
    start = np.ones(deg.size)
    largest = spla.eigsh(S, k=3, which="LA", return_eigenvectors=False, v0=start)
    smallest = spla.eigsh(S, k=1, which="SA", return_eigenvectors=False, v0=start)
    lambda_2 = np.sort(largest)[::-1][1]
    return lambda_2, smallest[0]


def second_eigenvalue_modulus(lambda_2, lambda_min):
    """Second-largest |eigenvalue| of P. It sets how fast x P^k settles (like |lambda_2|^k)."""
    return max(abs(lambda_2), abs(lambda_min))


# ---------------------------------------------------------------- spectral view of a set

def spectral_weights(A, deg, beta, holders):
    """Eigenvalues lambda_j of P and the weights a_j that a view S puts on them.

    With pi1 the alpha = 1 stationary distribution, C = diag(sqrt(pi1)) and
    S_sym = C P C^{-1} = sum_j lambda_j v_j v_j^T (orthonormal v_j), we get for
    the uniform distribution u and the indicator 1_S of the holders

        (u P^k)(S) = (u C^{-1}) S_sym^k (C 1_S) = sum_j lambda_j^k a_j ,
        a_j = (u C^{-1} v_j) * (v_j^T C 1_S).

    The j = 1 term (lambda = 1) is a_1 = pi1(S); the others decay like lambda_j^k.
    Returns (eigenvalues, weights), sorted from largest eigenvalue to smallest.
    Dense: takes several seconds at n = 4039.
    """
    n = deg.size
    c = np.sqrt(stationary_exact(A, deg, beta))
    eigenvalues, vectors = np.linalg.eigh(symmetric_form(A, deg, beta).toarray())
    left = (1 / (n * c)) @ vectors              # u C^{-1} v_j for every j
    right = c[holders] @ vectors[holders, :]    # v_j^T C 1_S for every j
    largest_first = np.argsort(-eigenvalues)
    return eigenvalues[largest_first], (left * right)[largest_first]


def share_from_spectrum(eigenvalues, weights, alpha):
    """Exact apparent share from the spectral weights.

    pi = (1 - alpha) sum_k alpha^k u P^k, and summing the geometric series in each
    eigen-direction gives
        pi(S) = sum_j a_j (1 - alpha) / (1 - alpha lambda_j).
    (The lambda = 1 term is just a_1 = pi1(S).)
    """
    return np.sum(weights * (1 - alpha) / (1 - alpha * eigenvalues))


def leading_spectral_weights(A, deg, beta, holders, m):
    """The m + 1 largest eigenvalues of P and the weights a_j of a view on them.

    Same quantities as spectral_weights, but found with the sparse solver, which
    only computes the top of the spectrum. Cheap even when n is large.
    Returns (eigenvalues, weights), largest eigenvalue (= 1) first.
    """
    n = deg.size
    c = np.sqrt(stationary_exact(A, deg, beta))
    # v0 fixes the starting vector of the iterative solver, so reruns agree exactly.
    eigenvalues, vectors = spla.eigsh(symmetric_form(A, deg, beta), k=m + 1, which="LA",
                                      v0=np.ones(n))
    left = (1 / (n * c)) @ vectors
    right = c[holders] @ vectors[holders, :]
    largest_first = np.argsort(-eigenvalues)
    return eigenvalues[largest_first], (left * right)[largest_first]


def corrected_share(p, eigenvalues, weights, alpha):
    """The shortcut, corrected with the leading eigenvalues of P.

    The exact share is  sum_j a_j (1 - alpha) / (1 - alpha lambda_j).  The shortcut
    p[alpha r + (1 - alpha)] keeps the first term (a_1 = p r, lambda_1 = 1) and
    treats every other eigenvalue as if it were 0, which turns its term into
    (1 - alpha) a_j. Here we treat the eigenvalues we are given exactly and only
    the remaining ones as 0. Because all the a_j add up to p, the remaining ones
    add up to p minus the weights we were given, so nothing else is needed.

    Give only (1, a_1) and this is the shortcut; give every eigenvalue and it is exact.
    """
    exact_part = np.sum(weights * (1 - alpha) / (1 - alpha * eigenvalues))
    rest = (1 - alpha) * (p - np.sum(weights))
    return exact_part + rest


def approximation_error_bound(pi1, pi1_of_holders, slem, alpha):
    """Upper bound on |p[alpha r + (1 - alpha)] - exact apparent share|.

    The error is  -alpha (1 - alpha) sum_{j >= 2} a_j lambda_j / (1 - alpha lambda_j).
    Each |lambda_j / (1 - alpha lambda_j)| is at most slem / (1 - alpha slem), and by
    Cauchy-Schwarz  sum_{j >= 2} |a_j| <= sqrt(chi2 * pi1(S) (1 - pi1(S)))  where
    chi2 = (1/n^2) sum_i 1/pi1_i - 1  measures how far uniform is from pi1.
    """
    n = pi1.size
    chi2 = np.sum(1 / pi1) / n ** 2 - 1
    spread = np.sqrt(chi2 * pi1_of_holders * (1 - pi1_of_holders))
    return alpha * (1 - alpha) * slem / (1 - alpha * slem) * spread
