"""Use Theorem 2, Corollary 3 and Corollary 4 from Lindqvist.

Schemes (exponential data, parametrisation rate = theta):
    "type1"   : stop at c                  (needs c)
    "type2"   : stop at X_{r:n}            (needs r)
    "hybrid1" : stop at min(X_{r:n}, c)    (needs c and r)
    "hybrid2" : stop at max(X_{r:n}, c)    (needs c and r)
"""

import numpy as np
from utils import Limits

SCHEMES = ("type1", "type2", "hybrid1", "hybrid2")


def _check_params(scheme, n, c, r):
    if scheme not in SCHEMES:
        raise ValueError(f"scheme must be one of {SCHEMES}, got {scheme!r}")
    if scheme != "type2" and c is None:
        raise ValueError(f"scheme {scheme!r} needs the censoring time c")
    if scheme != "type1":
        if r is None:
            raise ValueError(f"scheme {scheme!r} needs r")
        if not 1 <= r <= n:
            raise ValueError("r must satisfy 1 <= r <= n")


# compute observation T artificially (T = R / TTT for rate = theta)
def compute_tau(theta, U, scheme, c=None, r=None, theta_is_rate=True):
    rate = theta if theta_is_rate else 1 / theta
    x = np.sort(U / rate)
    _check_params(scheme, len(x), c, r)

    # stopping time of the experiment
    if scheme == "type1":
        stop = c
    elif scheme == "type2":
        stop = x[r - 1]
    elif scheme == "hybrid1":
        stop = min(x[r - 1], c)
    else:  # hybrid2
        stop = max(x[r - 1], c)

    numerator = np.sum(x <= stop)                # number of observed failures R
    denominator = np.sum(np.minimum(x, stop))    # total time on test
    return numerator / denominator


def solve_theta_for_u(U, t, scheme, c=None, r=None):
    """Solve tau(U, theta) = t for theta (rate parametrisation).

    Uses (A1) in Appendix A of Lindqvist. Loop index i is 1-based as in the
    paper, array access therefore uses i-1.
    """
    u = np.sort(U)
    n = len(u)
    _check_params(scheme, n, c, r)
    S = np.cumsum(u)  # S[i-1] = sum_{k=1}^i u_{k:n}

    def tail(i):  # Type-II solution with i observed failures
        return t * (S[i - 1] + (n - i) * u[i - 1]) / i

    if scheme == "type2":
        return tail(r)

    def orange(i):  # i in 1..n,   theta = u_{i:n} / c from the left
        return i * u[i - 1] / (c * (S[i - 1] + (n - i) * u[i - 1]))

    def yellow(i):  # i in 1..n-1, theta = u_{i+1:n} / c from the right
        return i * u[i] / (c * (S[i] + (n - i - 1) * u[i]))

    # range [lo, hi] of failure counts handled by the Type-I regime
    if scheme == "hybrid2":
        if t <= orange(r):                       # pure Type-II regime
            return tail(r)
        lo, hi = r, n
    else:  # type1, hybrid1
        if t <= orange(1):                       # = 1 / (n c)
            return u[0] / c
        lo, hi = 1, (n if scheme == "type1" else r)

    # plateaus: theta = u_{i:n} / c
    for i in range(lo + 1, hi + 1):
        if yellow(i - 1) < t <= orange(i):
            return u[i - 1] / c

    # Type-I segments with i observed failures
    for i in range(lo, hi):
        if orange(i) < t <= yellow(i):
            return t * S[i - 1] / (i - (n - i) * c * t)

    # remaining tail: t > orange(hi)
    return tail(hi)


# -------- Use Theorem 2 / Corollary 3 / 4 from Lindqvist --------------

# Precondition: DGF must be strictly increasing and bar theta has continuous dist'n
# This implementation only works for exponentially distributed data

# Params:
# T: observed value of t
# n: length of the vectors U_i
# k, m: see below
# k = 1,  m = 199  -> 0.99 CI (both sided)
# k = 5,  m = 999  -> 0.99 CI (both sided)
# k = 5,  m = 99   -> 0.9  CI (both sided)
# k = 50, m = 999  -> 0.9  CI (both sided)

# lower and upper are 1 - k/(m+1) CBs
# (lower, upper) is a 1 - 2k/(m+1) CI
def dgf_mc_CI(T, n, scheme, k, m=99, c=None, r=None, seed=None):
    if T == 0:
        raise ValueError("We condition on t > 0 to use Corollary 4.")
    rng = np.random.default_rng(seed)

    bar_theta = np.array([
        solve_theta_for_u(rng.exponential(scale=1.0, size=n), T, scheme, c=c, r=r)
        for _ in range(m)
    ])
    ordered_theta = np.sort(bar_theta)

    lower = ordered_theta[k - 1]   # in R: sorted_theta[k]
    upper = ordered_theta[m - k]   # in R: sorted_theta[m - k + 1]
    return Limits(lower, upper)


if __name__ == "__main__":
    alpha = 0.1
    m = 199
    k = 5
    n = 100
    n_sim = 1000
    theta = 1
    c = 0.5 * theta
    r = 50
    scheme = "hybrid2"
    seed = 2000
    rng = np.random.default_rng(2026)

    covered = 0
    for i in range(n_sim):
        if i % 100 == 0:
            print(f"n_sim = {i}")
        U = rng.exponential(scale=1.0, size=n)
        T = compute_tau(theta, U, scheme, c=c, r=r)
        lower, upper = dgf_mc_CI(T, n, scheme, k=k, m=m, c=c, r=r, seed=seed)
        covered += lower <= theta <= upper

    print(scheme, covered / n_sim)   # should be close to 1 - alpha