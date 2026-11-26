import time
import platform
import numpy as np
import pandas as pd
from pathlib import Path
import lindqvist_monte_carlo
import matplotlib.pyplot as plt

def coverage_study(scheme, n, nu, r, theta0=1.0, alpha=0.1, m=99,
                   n_sim=10_000, seed=2026):
    k = round(alpha / 2 * (m + 1))
    c = nu * theta0
    rng = np.random.default_rng(seed)

    covered = lower_miss = upper_miss = skipped = 0
    widths = []
    ci_time = 0.0                                   # time spent only in dgf_mc_CI

    t_start = time.perf_counter()
    for _ in range(n_sim):
        U = rng.exponential(size=n)
        T = lindqvist_monte_carlo.compute_tau(theta0, U, scheme, c=c, r=r)
        if T == 0:
            skipped += 1
            continue

        t0 = time.perf_counter()
        lo, up = lindqvist_monte_carlo.dgf_mc_CI(T, n, scheme, k=k, m=m, c=c, r=r,
                           seed=int(rng.integers(2**31)))
        ci_time += time.perf_counter() - t0

        covered    += lo <= theta0 <= up
        lower_miss += theta0 < lo
        upper_miss += theta0 > up
        widths.append(up - lo)
    total_time = time.perf_counter() - t_start

    n_eff = n_sim - skipped
    p = covered / n_eff
    return dict(scheme=scheme, n=n, nu=nu, r=r, nominal=1 - alpha,
                coverage=p, mc_se=np.sqrt(p * (1 - p) / n_eff),
                lower_miss=lower_miss / n_eff, upper_miss=upper_miss / n_eff,
                mean_width=np.mean(widths), skipped=skipped / n_sim,
                total_time_s=total_time,
                time_per_ci_ms=1000 * ci_time / n_eff)

def perform_coverage_study(n_sim = 10_000):
    t_all = time.perf_counter()
    rows = []
    for scheme in ["hybrid1", "hybrid2"]:
        for n in [20, 50, 100]:
            for nu in [0.5, 1.0, 2.0]:
                print(scheme, n, nu)
                rows.append(coverage_study(scheme, n, nu, r=n // 2, n_sim = n_sim))
    df = pd.DataFrame(rows)
    Path("data_comparison").mkdir(exist_ok=True)
    df.to_csv(f"data_comparison/coverage_hybrid_n_sim{n_sim}.csv", index=False)
    print(df.round(3))
    print(f"Total runtime: {time.perf_counter() - t_all:.1f} s")
    print(platform.processor(), platform.python_version(), np.__version__)




if __name__ == "__main__":
    perform_coverage_study(n_sim = 10_000)