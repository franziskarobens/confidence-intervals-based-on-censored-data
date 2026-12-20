"""
Solve F^MLE(t_obs) = 1 - alpha / 2 and F^MLE(t_obs) = alpha / 2 for theta.
Get the CDF of the MLE via CensoPy.
"""

import CensoPy
from scipy.optimize import brentq
from utils import Limits, Sample
import numpy as np


SCHEMES = ["type1", "type2", "hybrid1", "hybrid2"]
TITLES = {"type1": "Type-I", "type2": "Type-II",
          "hybrid1": "Hybrid Type-I", "hybrid2": "Hybrid Type-II"}


def check_parameters(scheme, r, c):
    if scheme == "type1" and c == None:
        raise ValueError(f"For scheme = {scheme}, we need c")
    elif scheme == "type2" and r == None:
        raise ValueError(f"For scheme = {scheme}, we need r")
    elif "hybrid" in scheme and (r == None or c == None): # hybrid censoring
        raise ValueError(f"For scheme = {scheme}, we need c and r")

def build_CS(scheme, n, r=None, c=None):
    check_parameters(scheme, r, c)
    if scheme == "hybrid1":
        return CensoPy.C_I_HCS(n=n, thresholds=[c], censoring_numbers=[r],
                               Digits=100, Method="analytic")
    if scheme == "hybrid2":
        return CensoPy.C_II_HCS(n=n, thresholds=[c, 'inf'], censoring_numbers=[n, r],
                                Digits=100, Method="analytic")
    if scheme == "type1":
        return CensoPy.C_I_HCS(n=n, thresholds=[c], censoring_numbers=[n],
                               Digits=100, Method="analytic")
    if scheme == "type2":
        return CensoPy.C_II_HCS(n=n, thresholds=['inf'], censoring_numbers=[r],
                            Digits=100, Method="analytic")
    raise ValueError(f"Unknown censoring scheme = {scheme}")

def pivot_CI(CS, t, alpha, max_doublings=60):
    F = lambda th: CS.cdf_MLE(t=t, theta=th)

    def root(target):
        lo, hi = t / 2, t * 2
        # F is decreasing in theta: need F(lo) >= target >= F(hi)
        for _ in range(max_doublings):
            f_lo = F(lo) - target
            if np.isnan(f_lo):
                raise RuntimeError(f"CDF is NaN at lo={lo}")
            if f_lo >= 0:
                break
            lo /= 2
        else:
            raise RuntimeError(f"F never reaches {target} for small theta (t={t})")

        for _ in range(max_doublings):
            f_hi = F(hi) - target
            if np.isnan(f_hi):
                raise RuntimeError(f"CDF is NaN at hi={hi}")
            if f_hi <= 0:
                return brentq(lambda th: F(th) - target, lo, hi, xtol=1e-8)
            hi *= 2
        return np.inf      # F stays above target: no finite solution, limit is +inf

    return Limits(root(1 - alpha / 2), root(alpha / 2))
    

def find_CI_pivoting_with_censopy(data: Sample, alpha, scheme, r=None, c=None):
    CS = build_CS(scheme, data.n, r=r, c=c)
    return pivot_CI(CS, data.MLE, alpha)