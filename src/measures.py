"""Quantities computed from pi: how big a view looks compared with how big it is."""

import numpy as np


def connectedness_order(deg):
    """Accounts sorted from best connected (highest degree) to least."""
    return np.argsort(-deg)


def apparent_share(pi, holders):
    """Apparent share of a view = sum of pi over the accounts holding it."""
    return pi[holders].sum()


def random_view_shares(pi, n_holders, n_draws, seed):
    """Apparent share of a view held by n_holders random accounts, for n_draws draws."""
    rng = np.random.default_rng(seed)
    n = pi.size
    shares = []
    for _ in range(n_draws):
        holders = rng.choice(n, n_holders, replace=False)
        shares.append(apparent_share(pi, holders))
    return np.array(shares)


def p_star(pi, order):
    """Smallest fraction p such that the first p*n accounts in `order` reach 50% apparent share."""
    running_share = np.cumsum(pi[order])
    n_needed = np.searchsorted(running_share, 0.5) + 1
    return n_needed / pi.size


def local_majority_share(A, deg, holders):
    """Share of users for whom more than 50% of their friends hold the view."""
    holds = np.zeros(deg.size)
    holds[holders] = 1
    friend_fraction = (A @ holds) / deg      # fraction of i's friends who hold the view
    return (friend_fraction > 0.5).mean()


def degree_ratio(deg, holders):
    """r = holders' mean degree / overall mean degree."""
    return deg[holders].mean() / deg.mean()


def approximate_share(p, r, alpha):
    """Approximation p [alpha r + (1 - alpha)] to the apparent share.

    With probability 1 - alpha the walker is at a random account (share p);
    with probability alpha it followed the feed, and we pretend the feed step
    started from the alpha = 1 stationary distribution (share p r).
    """
    return p * (alpha * r + (1 - alpha))


def mixed_order(order, q, rng):
    """Ordering of all accounts that is only partly tied to connectedness.

    `order` is the ranking by degree. Position j of the new ordering goes to the
    j-th best-connected account with probability q; otherwise (or if that account
    was already used) it goes to a random account that has not been used yet.
    q = 1 gives the degree ordering back, q = 0 a uniformly random ordering.

    A view of size k is held by the first k accounts of the result, so roughly a
    fraction q of its holders are top-k accounts and the rest are random.
    """
    n = order.size
    random_order = rng.permutation(n)
    keep_top = rng.random(n) < q
    used = np.zeros(n, dtype=bool)
    result = np.empty(n, dtype=int)
    next_random = 0    # position in random_order of the next candidate
    for position in range(n):
        account = order[position]
        if not keep_top[position] or used[account]:
            while used[random_order[next_random]]:
                next_random += 1
            account = random_order[next_random]
        used[account] = True
        result[position] = account
    return result
