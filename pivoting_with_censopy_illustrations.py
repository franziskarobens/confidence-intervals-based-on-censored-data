from pathlib import Path

import numpy as np
import time
import matplotlib.pyplot as plt

from pivoting_with_censopy import SCHEMES, TITLES, build_CS, draw_sample, pivot_CI, find_CI_pivoting_with_censopy
from utils import kalbfleisch_sample

def plot_CDFs(n=100, r=50, c=1, t_fixed=1.0, alpha=0.01,
              theta_min=0.2, theta_max=5.0, n_grid=100):
    """
    For all schemes: plot theta -> F_theta^MLE(t_fixed) for a fixed value t_fixed
    of the MLE. The dashed lines are alpha/2 and 1 - alpha/2; their intersections
    with the curve are the limits of the pivoting CI for t_obs = t_fixed.
    """
    thetas = np.linspace(theta_min, theta_max, n_grid)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)

    for ax, scheme in zip(axes.ravel(), SCHEMES):
        CS = build_CS(scheme, n=n, r=r, c=c)
        y = [CS.cdf_MLE(t=t_fixed, theta=th) for th in thetas]

        ax.plot(thetas, y, color="C0", linewidth=1.8)
        ax.axhline(1 - alpha / 2, color="gray", ls="--", linewidth=1)
        ax.axhline(alpha / 2, color="gray", ls="--", linewidth=1)
        ax.set_ylim(-0.1, 1.1)
        ax.set_title(TITLES[scheme])
        ax.grid(alpha=0.3)

    for ax in axes[1]:
        ax.set_xlabel(r"$\theta$")
    for ax in axes[:, 0]:
        ax.set_ylabel(rf"$F_\theta^{{\hat\theta}}({t_fixed})$")

    fig.suptitle(rf"$n={n}$, $r={r}$, $c={c}$, $t={t_fixed}$")
    fig.tight_layout()

    out_dir = Path("figures") / "pivoting"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"cdf_in_theta_t{t_fixed}.png", dpi=300, bbox_inches="tight")
    plt.show()


def plot_pivoting_illustration(n=100, r=50, c=1, theta=1.0, alpha=0.1, seed=2026):
    rng = np.random.default_rng(seed)
    U = rng.exponential(scale=1.0, size=n)          # the same data for all schemes
    print([round(u, 2) for u in U])
    # 1) same U, different censoring scheme -> different MLE and CI
    results = {}
    for scheme in SCHEMES:
        sample = draw_sample(theta=theta, n=n, c=c, r=r, rng=rng,
                             scheme=scheme, theta_is_rate=False, U=U)
        CS = build_CS(scheme, n=n, r=r, c=c)
        ci = pivot_CI(CS, sample.MLE, alpha)
        results[scheme] = (sample, CS, ci)

    # 2) common theta-range, so that the panels are comparable
    lo = 0.5 * min(res[2].lower for res in results.values())
    hi = 1.5 * max(res[2].upper for res in results.values())
    thetas = np.linspace(lo, hi, 60)

    # 3) plot
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    for ax, scheme in zip(axes.ravel(), SCHEMES):
        sample, CS, ci = results[scheme]
        y = [CS.cdf_MLE(t=sample.MLE, theta=th) for th in thetas]

        ax.plot(thetas, y, color="C0")
        ax.axhline(1 - alpha / 2, color="gray", ls="--", lw=1)
        ax.axhline(alpha / 2, color="gray", ls="--", lw=1)
        ax.axvline(ci.lower, color="C3", lw=1, label="CI limits")
        ax.axvline(ci.upper, color="C3", lw=1)
        ax.axvline(sample.MLE, color="C2", ls="-.", lw=1.2,
                   label=r"observed $\hat\theta$")
        ax.axvline(theta, color="black", ls=":", lw=1, label=r"true $\theta$")
        ax.set_title(f"{TITLES[scheme]}: CI = [{ci.lower:.2f}, {ci.upper:.2f}], "
                     rf"$R={sample.R}$")
        ax.set_ylim(0, 1)
        ax.grid(alpha=0.3)

    for ax in axes[1]:
        ax.set_xlabel(r"$\theta$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$F_\theta^{\hat\theta}(t_{\mathrm{obs}})$")
    axes[0, 0].legend(fontsize=8)
    fig.tight_layout()

    out = Path("figures") / "pivoting"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "pivoting_illustration.png", dpi=300, bbox_inches="tight")
    plt.show()



def plot_CI_limits_vs_t(n=100, r=50, c=1, alpha=0.1, t_range=(0.6, 1.6), n_grid=25):
    ts = np.linspace(*t_range, n_grid)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)

    for ax, scheme in zip(axes.ravel(), SCHEMES):
        CS = build_CS(scheme, n=n, r=r, c=c)
        lims = [pivot_CI(CS, t, alpha) for t in ts]
        ax.fill_between(ts, [l.lower for l in lims], [l.upper for l in lims],
                        alpha=0.3, color="C0", label="CI")
        ax.plot(ts, ts, color="black", lw=1, ls="--", label=r"$y=t$")
        ax.set_title(TITLES[scheme])
        ax.grid(alpha=0.3)

    for ax in axes[1]:
        ax.set_xlabel(r"observed $\hat\theta$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\theta$")
    axes[0, 0].legend()
    fig.tight_layout()
    out = Path("figures") / "pivoting"; out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "ci_limits_vs_t.png", dpi=300, bbox_inches="tight")
    plt.show()


def plot_many_CIs(n=100, r=50, c=1, theta=1.0, alpha=0.1, n_sim=40, seed=2026):
    rng = np.random.default_rng(seed)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharey=True)

    for ax, scheme in zip(axes.ravel(), SCHEMES):
        CS = build_CS(scheme, n=n, r=r, c=c)
        hits, total = 0, 0
        for i in range(n_sim):
            s = draw_sample(theta=theta, n=n, c=c, r=r, rng=rng,
                            scheme=scheme, theta_is_rate=False)
            if np.isnan(s.MLE):
                continue
            ci = pivot_CI(CS, s.MLE, alpha)
            ok = ci.lower <= theta <= ci.upper
            hits += ok; total += 1
            ax.vlines(i, ci.lower, ci.upper, color="C0" if ok else "C3", lw=2)
            ax.plot(i, s.MLE, "k.", ms=3)
        ax.axhline(theta, color="black", ls=":", lw=1)
        ax.set_title(f"{TITLES[scheme]} (covered {hits}/{total})")
        ax.set_xlabel("simulation run")
    axes[0, 0].set_ylabel(r"$\theta$"); axes[1, 0].set_ylabel(r"$\theta$")
    fig.tight_layout()
    out = Path("figures") / "pivoting"; out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "many_CIs.png", dpi=300, bbox_inches="tight")
    plt.show()


def CI_for_kalbfleisch(c):

    scheme = "type1"

    r = None

    sample = kalbfleisch_sample(c)
    print(sample.X)
    t0 = time.perf_counter()
    ci = find_CI_pivoting_with_censopy(data = sample, alpha = 0.05, scheme=scheme, c=c)
    elapsed = time.perf_counter() - t0

    print(f"scheme = {scheme}, r = {r}, c = {c}: CI = [{ci.lower:.2f}, {ci.upper:.2f}], "
        f"time = {elapsed:.1f} seconds, R = {sample.R}")

    print(f"{sample.MLE}")