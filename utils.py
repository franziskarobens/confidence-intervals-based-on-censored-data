from collections import namedtuple
import numpy as np
from dataclasses import dataclass
from typing import Literal, Optional

Limits = namedtuple("Limits", ["lower", "upper"])
Constants = namedtuple("Limits", ["c_lower", "c_upper"])
Scheme = Literal["type1", "type2", "hybrid1", "hybrid2"]
 

def get_MLE(X, c, theta_is_rate=True):
    X = np.asarray(X, dtype=float)
    TTT = np.minimum(X, c).sum()
    R = np.sum(X < c)
    MLE = R / TTT if theta_is_rate else TTT / R
    return TTT, R, MLE


# ---------------------------------------------------------------------------
# create data
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Sample:
    n: int          # sample size
    scale: float    # parameter
    c: float        # censoring time
    U: float        # random vector on which the observation is based
    X: float        # observation
    R: int          # number of observed values
    TTT: float      # total time on test
    MLE: float      # MLE = R / TTT (for Exp(rate = 1/theta))

    @classmethod
    def from_lifetimes(cls, X, scheme: Scheme, c: float | None = None,
                       r: int | None = None, scale: float | None = None,
                       U=None) -> "Sample":
        x = np.sort(np.asarray(X, dtype=float))
        n = len(x)

        if scheme in ("type1", "hybrid1", "hybrid2") and c is None:
            raise ValueError(f"{scheme} needs a censoring time c")
        if scheme in ("type2", "hybrid1", "hybrid2"):
            if r is None or not 1 <= r <= n:
                raise ValueError(f"{scheme} needs 1 <= r <= n")

        if scheme == "type1":
            stop = c
        elif scheme == "type2":
            stop = x[r - 1]
        elif scheme == "hybrid1":          # stop at min(X_(r), c)
            stop = min(x[r - 1], c)
        elif scheme == "hybrid2":          # stop at max(X_(r), c)
            stop = max(x[r - 1], c)
        else:
            raise ValueError(f"unknown scheme {scheme!r}")

        R = int(np.sum(x <= stop))
        TTT = float(np.sum(x[:R]) + (n - R) * stop)
        MLE = TTT / R if R > 0 else None

        return cls(n=n, c=c, X=tuple(x),
                   R=R, TTT=TTT, MLE=MLE, scale=scale,
                   U=None if U is None else tuple(U))

    @classmethod
    def simulate(cls, n: int, scale: float, scheme: Scheme,
                 c: float | None = None, r: int | None = None,
                 rng: np.random.Generator | None = None) -> "Sample":
        """DGF: X_i = -scale * log(U_i), U_i ~ U(0,1)."""
        rng = np.random.default_rng() if rng is None else rng
        U = rng.uniform(size=n)
        X = -scale * np.log(U)
        return cls.from_lifetimes(X, scheme, c=c, r=r, scale=scale, U=U)


def kalbfleisch_sample(c: float = np.inf) -> Sample:
    """Kalbfleisch data as a Sample, optionally Type-I censored at time c."""
    kalbfleisch_data = np.array([4, 5, 8, 11, 20, 29, 35, 40, 66, 70], dtype=float)
    x = np.sort(kalbfleisch_data)
    n = len(x)

    observed = x[x <= c]
    R = len(observed)
    TTT = observed.sum() + (n - R) * (c if np.isfinite(c) else 0.0)
    MLE = TTT / R if R > 0 else np.nan

    return Sample(
        n=n,
        scale=np.nan,   # true parameter unknown for real data
        c=c,
        U=None,         # no underlying uniform sample for real data
        X=kalbfleisch_data,
        R=R,
        TTT=TTT,
        MLE=MLE,
    ) 


def draw_sample_type_1(theta, n, nu, rng, theta_is_rate=True) -> Sample:
    """
    Draw a Type-I censored exponential sample.
    theta_is_rate=False: X ~ Exp(rate = 1/theta), i.e. X = theta * U
    theta_is_rate=True:  X ~ Exp(rate = theta), i.e. X = U / theta
    """
    scale = 1 / theta if theta_is_rate else theta   # mean of X
    c = nu * scale                                  # censoring time
    U = rng.exponential(scale=1.0, size=n)          # U ~ Exp(1)
    X = scale * U
    R = int(np.sum(X < c))
    TTT = float(np.sum(np.minimum(X, c)))

    # MLE of theta; undefined if no failure is observed
    if R == 0:
        MLE = np.nan
    else:
        MLE = R / TTT if theta_is_rate else TTT / R

    return Sample(n, scale, c, U, X, R, TTT, MLE)



def draw_sample(theta, n, c, r, rng, scheme, theta_is_rate, U=None) -> Sample:
    if scheme not in ("type1", "type2", "hybrid1", "hybrid2"):
        raise ValueError(f"Unknown scheme: {scheme}")
    if scheme != "type1" and not (1 <= r <= n):
        raise ValueError(f"Need 1 <= r <= n, got r={r}, n={n}")

    scale = 1 / theta if theta_is_rate else theta   # mean of X
    if U is None:
        U = rng.exponential(scale=1.0, size=n)      # U ~ Exp(1)
    X = scale * U

    # stopping time of the experiment
    if scheme == "type1":
        C_stop = c
    else:
        X_r = np.partition(X, r - 1)[r - 1]         # r-th order statistic X_{r:n}
        if scheme == "type2":
            C_stop = X_r
        elif scheme == "hybrid1":
            C_stop = min(X_r, c)
        else:                                       # hybrid2
            C_stop = max(X_r, c)

    R = int(np.sum(X <= C_stop))                    # observed failures
    TTT = float(np.sum(np.minimum(X, C_stop)))      # total time on test

    # MLE; undefined if no failure is observed
    if R == 0:
        MLE = np.nan
    else:
        MLE = R / TTT if theta_is_rate else TTT / R

    return Sample(n, scale, c, U, X, R, TTT, MLE)