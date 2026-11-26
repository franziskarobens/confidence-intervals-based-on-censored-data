"""
Compare Ci (Type I specific) and Ci (Sundberg) for type I censored exponential data.

- plot n vs P(non coverage) for both methods (simulation)
- plot n vs mean width of the interval
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import norm


from utils import Limits, get_MLE
import sundberg_type_I
import sundberg_type_II


def compare_CI(method_nr, alpha, theta, nu, n_sim, seed):
    rng = np.random.default_rng(seed)
    c = nu * theta
    z = norm.ppf(1 - alpha / 2)   

    # handle pathological cases (C2 negative width) 
    R_min = z**2 if method_nr == 2 else 0

    n_range = list(range(4, 51))

    noncov_I, noncov_II = [], []
    width_I, width_II = [], []

    for n in n_range:
        print(n)
        miss_I = miss_II = 0
        w_I, w_II = [], []
        n_valid = 0

        for _ in range(n_sim):
            X = rng.exponential(scale=1 / theta, size=n) # rate = theta
            _, R, MLE = get_MLE(X, c, theta_is_rate=True)
            
            if R <= R_min:                    # CI undefined
                continue
            n_valid += 1

            C_func = getattr(sundberg_type_I, f"C{method_nr}")
            C_I = C_func(n, c, X, alpha)
            
            c_lower, c_upper = sundberg_type_II.CI(method_nr = method_nr, r=R, alpha=alpha, theta_is_rate=True)
            C_II = Limits(c_lower * MLE, c_upper * MLE)
            
            if not (C_I.lower <= theta <= C_I.upper):
                miss_I += 1
            if not (C_II.lower <= theta <= C_II.upper):
                miss_II += 1

            w_I.append(C_I.upper - C_I.lower)
            w_II.append(C_II.upper - C_II.lower)

        noncov_I.append(miss_I / n_valid)
        noncov_II.append(miss_II / n_valid)
        width_I.append(np.mean(w_I))
        width_II.append(np.mean(w_II))
        
        print(f"width_I = {np.mean(w_I)}")
        print(f"width_II = {np.mean(w_II)}")

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))

    ax[0].plot(n_range, noncov_I, color="red", label=f"C{method_nr} Type I")
    ax[0].plot(n_range, noncov_II, color="blue", label=f"C{method_nr} Sundberg")
    ax[0].axhline(alpha, color="gray", ls="--", label=r"nominal $\alpha$")
    ax[0].set_xlabel("n")
    ax[0].set_ylabel("P(non coverage)")
    ax[0].legend()

    ax[1].plot(n_range, width_I, color="red")#, label=f"C{method_nr} Type I")
    ax[1].plot(n_range, width_II, color="blue")#, label=f"C{method_nr} Sundberg")
    ax[1].set_xlabel("n")
    ax[1].set_ylabel("mean width")
    ax[1].legend()

    plt.tight_layout()
    plt.show()


    out_dir = Path("figures") / "compare_type_I_type_II"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"C{method_nr}.png", dpi=300, bbox_inches="tight")



def examine_non_cov(method_nr, alpha, theta, nu, n_sim, seed):
    rng = np.random.default_rng(seed)
    c = nu * theta

    n_range = list(range(4, 13))

    noncov_I, noncov_II = [], []
    width_I, width_II = [], []
    rows = []                                   # one row per (n, j)

    C_func = getattr(sundberg_type_I, f"C{method_nr}")   # look up once

    for n in n_range:
        miss_I = miss_II = 0
        w_I, w_II = [], []
        n_valid = 0

        # counters per number of observed failures j = R (index 0..n)
        count_R   = np.zeros(n + 1, dtype=int)
        miss_R_I  = np.zeros(n + 1, dtype=int)
        miss_R_II = np.zeros(n + 1, dtype=int)

        for _ in range(n_sim):
            X = rng.exponential(scale=1 / theta, size=n)  # rate = theta
            _, R, MLE = get_MLE(X, c, theta_is_rate=True)

            if R == 0:                    # CI undefined
                continue
            n_valid += 1

            C_I = C_func(n, c, X, alpha)

            c_lower, c_upper = sundberg_type_II.CI(
                method_nr=method_nr, r=R, alpha=alpha, theta_is_rate=True)
            C_II = Limits(c_lower * MLE, c_upper * MLE)

            count_R[R] += 1
            if not (C_I.lower <= theta <= C_I.upper):
                miss_I += 1
                miss_R_I[R] += 1
            if not (C_II.lower <= theta <= C_II.upper):
                miss_II += 1
                miss_R_II[R] += 1

            w_I.append(C_I.upper - C_I.lower)
            w_II.append(C_II.upper - C_II.lower)

        noncov_I.append(miss_I / n_valid)
        noncov_II.append(miss_II / n_valid)
        width_I.append(np.mean(w_I))
        width_II.append(np.mean(w_II))

        # ---- print P(R=j) and g_n(j) for this n ----
        print(f"\nn = {n}:  non-cov I = {noncov_I[-1]:.3f},  "
              f"non-cov II = {noncov_II[-1]:.3f}  (n_valid = {n_valid})")
        print("   j   P(R=j)   g_I(j)   g_II(j)   contr_I")
        for j in range(1, n + 1):
            if count_R[j] == 0:
                continue
            p_j = count_R[j] / n_valid
            g_I = miss_R_I[j] / count_R[j]
            g_II = miss_R_II[j] / count_R[j]
            print(f"  {j:2d}   {p_j:.4f}   {g_I:.3f}    {g_II:.3f}    {p_j * g_I:.4f}")
            rows.append(dict(n=n, j=j, P_R=p_j, g_I=g_I, g_II=g_II,
                             count=count_R[j]))

    return noncov_I, noncov_II, width_I, width_II, pd.DataFrame(rows)


if __name__ == "__main__":
    alpha = 0.1
    theta = 1
    nu = 0.5
    n_sim = 100_000
    seed = 2026

    compare_CI(5, alpha, theta, nu, n_sim, seed)
    #examine_non_cov(1, alpha, theta, nu, n_sim, seed)