"""
Compare Methods to derive a CI for exponentially distributed Type-I censored data 
Measure: Coverage Probability, Average CI Width, Running Time.
Observed methods:
- Sundberg C1 - C7
- Lindqvist Monte Carlo Simulation (see Corollary 4 in Lindqvist)
"""

import time
from dataclasses import dataclass
from typing import Callable
from Sundberg import sundberg_type_I
from Sundberg import sundberg_type_II
from Lindqvist import lindqvist_monte_carlo

import numpy as np
import pandas as pd
from scipy.stats import norm


# ---------------------------------------------------------------------------
# create data
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Sample:
    n: int          # sample size
    c: float        # censoring time
    U: float        # random vector on which the observation is based
    X: float        # observation
    R: int          # number of observed values
    TTT: float      # total time on test
    MLE: float      # MLE = R / TTT (for Exp(rate = 1/theta))


def draw_sample(theta, n, nu, rng, theta_is_rate=True) -> Sample:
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

    return Sample(n, c, U, X, R, TTT, MLE)

# --- Define all methods observed -----------------------------------------

# every method is (int: r, float: alpha) -> (float: c_l)
Method = Callable[[int, float], tuple[float, float]]


def make_sundberg_type_I(method_nr: int) -> Method:
    def method(sample, alpha):
        lower_bound, upper_bound = sundberg_type_I.CI(method_nr=method_nr, n=sample.n, c=sample.c, X=sample.X, alpha=alpha, theta_is_rate=True)
        return lower_bound, upper_bound 
    return method


def make_sundberg_type_II(method_nr: int) -> Method:
    def method(sample, alpha):
        c_lower, c_upper = sundberg_type_II.CI(method_nr=method_nr, r=sample.R, alpha=alpha, theta_is_rate=True)
        return c_lower * sample.MLE, c_upper * sample.MLE 
    return method


def make_lindqvist_monte_carlo(m: int, k: int) -> Method:
    def method(sample, alpha):
        level = 2 * k / (m + 1)
        if alpha != level:
            raise ValueError(f"This method has level {level}, got alpha={alpha}.")
        return lindqvist_monte_carlo.dgf_mc_CI(T=sample.MLE, n=sample.n, c=sample.c, k=k, m=m, scheme="type1")
    return method

# (m, k) pairs, alpha = 2k/(m+1)
DGF_CONFIGS_0_1 = [(99, 5), (999, 50)]   # alpha = 0.1
DGF_CONFIGS_0_01 = [(199, 1), (999, 5)]   # alpha = 0.01


# define all methods
METHODS_0_1: dict[str, Method] = {
    **{f"C{i}_Sundberg_I": make_sundberg_type_I(i) for i in range(1, 5)},
    **{f"C{i}_Sundberg_II": make_sundberg_type_II(i) for i in range(1, 8)},
    **{f"Lindqvist_MC_k{k}_m{m}": make_lindqvist_monte_carlo(m, k) for m, k in DGF_CONFIGS_0_1},
}

METHODS_0_01: dict[str, Method] = {
    **{f"C{i}_Sundberg_I": make_sundberg_type_I(i) for i in range(1, 5)},
    **{f"C{i}_Sundberg_II": make_sundberg_type_II(i) for i in range(1, 8)},
    **{f"Lindqvist_MC_k{k}_m{m}": make_lindqvist_monte_carlo(m, k) for m, k in DGF_CONFIGS_0_01},
}

# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------

def run_scenario(theta, n, nu, alpha, n_sim, seed):
    z = norm.ppf(1 - alpha / 2) # for C2

    if alpha == 0.1:
        methods = METHODS_0_1
    elif alpha == 0.01:
        methods = METHODS_0_01
    else:
        raise ValueError(f"Unknown value for alpha = {alpha}")

    rng = np.random.default_rng(seed)
    stats_ = {name: dict(n_ok=0, n_failed=0, cover=0, miss_low=0, miss_up=0,
                         width=0.0, time=0.0)
              for name in methods}

    for _ in range(n_sim):                       # one pass per sample
        # R = 0: no interval exists for any method
        sample = draw_sample(theta, n, nu, rng)
        if sample.R == 0:
            for d in stats_.values():
                d["n_failed"] += 1
            continue

        for name, method in methods.items():
            d = stats_[name]

            # C2 limits are invalid for R <= z^2
            if name == "C2_Sundberg_II" and sample.R <= z**2:
                d["n_failed"] += 1
                continue

            t0 = time.perf_counter()
            lower, upper = method(sample, alpha)
            elapsed = time.perf_counter() - t0

            d["time"] += elapsed
            d["n_ok"] += 1
            d["cover"] += lower <= theta <= upper
            d["miss_low"] += theta < lower
            d["miss_up"] += theta > upper
            d["width"] += upper - lower

    rows = []
    for name, d in stats_.items():
        n_ok = d["n_ok"]
        if n_ok == 0:
            continue
        p = d["cover"] / n_ok
        rows.append({
            "method": name, "theta": theta, "n": n, "nu": nu, "c": nu * theta,
            "P(censored)": np.exp(-nu),
            "share_valid": n_ok / n_sim,          # share of samples with a valid CI
            "coverage": p,
            "mc_se": np.sqrt(p * (1 - p) / n_ok),
            "miss_below": d["miss_low"] / n_ok,
            "miss_above": d["miss_up"] / n_ok,
            "mean_width": d["width"] / n_ok,
            "ms_per_ci": 1000 * d["time"] / n_ok,
        })
    return rows


def run_comparison(alpha, theta, n_sim, max_n=50):
    rows = []
    for n in range(4, max_n+1):      # 10, 50, 100, 1000
        for nu in (0.5, 1, 2):         # 0.5, 1, 2
            print(f"Scenario n={n}, nu={nu} ...", flush=True)
            rows += run_scenario(theta, n, nu, alpha, n_sim,
                                 seed= 1000 * n + int(10 * nu))

    df = pd.DataFrame(rows)
    df.to_csv(f"data_comparison/ci_comparison_alpha{alpha}_nsim{n_sim}.csv", index=False)


if __name__ == "__main__":
    run_comparison(alpha=0.1, theta=1, n_sim=3_000, max_n=50)
